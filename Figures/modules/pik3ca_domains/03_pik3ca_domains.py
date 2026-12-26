#!/usr/bin/env python3
"""Step 3 (after out/ is copied back from the cluster): PIK3CA mutation topography and domain enrichment by cohort.

Figure 2 panel e.

INPUT
  (paths relative to the project folder)
  dNdS_PIK3CA_domains/out/PIK3CA_mutations.tsv, tumour_groups.tsv      written on the cluster by 01_collect_mutations.py
  Figures/inputs/derived/covariates.tsv                                covariates of the figures
  Figures/modules/driver_landscape/out/OSCC_Figure2.per_sample.tsv     calls of PIK3CA (hotspot mutation, amplification)
  Mutational_signature/SPA_MSA/results/OSCC_COSMIC_v3.6/output_tables/OSCC_SBS_COSMIC/pruned_attribution_OSCC_SBS_COSMIC_SBS_abs_mutations.csv
                                                                       MSA SBS activities (APOBEC = SBS2 + SBS13)
  Figures/modules/driver_landscape/oncoplot_TSG_oncogene_seperated_ver.py   Firth logistic regression (imported)

METHOD
  Mutations: missense and in-frame changes of PIK3CA (PASS). Domain by residue of p110-alpha (settings below).
  A tumour is "kinase" if it has a kinase-domain mutation, "helical" if it has a helical-domain mutation (it can be both).
  1. Among mutated tumours: kinase against helical, TW against each comparator, Fisher's exact test (tumours with both left out).
  2. Among all tumours: Firth-penalised logistic regression of the domain call on TW (against each comparator and against both),
     adjusted for age, sex, tumour purity, smoking, alcohol, primary site and stage; then also for log2 TMB; then also for
     APOBEC activity (log2 of 1 + SBS2 + SBS13, MSA), because E542K and E545K lie in the motif that APOBEC mutates.
  3. Within TW: chewers against never-chewers, same model.
  Models with fewer than 5 tumours with or without the event are not fitted.

OUTPUT (out/)
  PIK3CA_mutations_annotated.tsv, PIK3CA_tumour_calls.tsv, PIK3CA_domain_counts.tsv, PIK3CA_domain_tests.tsv, PIK3CA_summary.txt
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, fisher_exact

HERE = Path(__file__).resolve().parent
FIGURES = HERE.parents[1]
SOURCE = FIGURES.parent / "dNdS_PIK3CA_domains" / "out"       # dNdScv run on the cluster: mutation list, tumour groups
IN, OUT = FIGURES / "modules" / "driver_landscape", HERE / "out"
OUT.mkdir(exist_ok=True)
warnings.filterwarnings("ignore")
sys.path.insert(0, str(IN))
from oncoplot_TSG_oncogene_seperated_ver import fit_firth_logistic, _firth_state  # noqa: E402

# ---------------------------------------------------------------------------- settings
# Residues of p110-alpha (PIK3CA, 1,068 amino acids). ABD, RBD, C2 and helical: UniProt P42336. Kinase: residues 697-1068, the catalytic
# domain of the crystal structure with its C-terminal tail, so that H1047 and the rare C-terminal changes are counted as kinase.
DOMAINS = [("ABD", 16, 105), ("RBD", 187, 289), ("C2", 330, 487), ("Helical", 517, 694), ("Kinase", 697, 1068)]
HOTSPOT_HELICAL, HOTSPOT_KINASE = {542, 545, 546}, {1047}
PROTEIN_CHANGING = ["Missense_Mutation", "In_Frame_Del", "In_Frame_Ins"]
MIN_EVENTS = 5
RENAME = {"HNC4041_2": "HNC4041", "HNC4046_2": "HNC4046"}
BASE = ["age", "male", "purity", "smoker", "drinker", "site_buccal", "site_tongue", "stage_late"]
BASE_TEXT = "age, sex, tumour purity, smoking, alcohol, primary site and stage"


def stop(msg):
    sys.exit(f"ERROR: {msg}")


def norm(s):
    s = str(s).strip()
    s = s[:-2] if s.endswith("_A") else s
    return RENAME.get(s, s)


def domain(res):
    for name, a, b in DOMAINS:
        if a <= res <= b:
            return name
    return "Linker / other"


# ---------------------------------------------------------------------------- model (as in Figure 6)
def design(sub, cols):
    X, names = [np.ones(len(sub))], ["intercept"]
    for c in cols:
        v = sub[c].to_numpy(float)
        if np.nanstd(v) > 0:
            X.append(v)
            names.append(c)
    X = np.column_stack(X)
    keep = [0]
    for j in range(1, X.shape[1]):
        if np.linalg.matrix_rank(X[:, keep + [j]]) > len(keep):
            keep.append(j)
    return X[:, keep], [names[j] for j in keep]


def _firth(X, y, fixed=None):
    beta, llf, ok, _ = fit_firth_logistic(X, y, fixed_zero_index=fixed)
    if ok:
        return beta, llf, True
    free = [i for i in range(X.shape[1]) if i != fixed]
    beta = np.array(beta, float)
    for _ in range(2000):
        info, score, _ll = _firth_state(X, y, beta)
        if np.max(np.abs(score[free])) < 1e-8:
            ok = True
            break
        step = np.linalg.solve(info[np.ix_(free, free)], score[free])
        if np.max(np.abs(step)) > 5:
            step *= 5 / np.max(np.abs(step))
        beta[free] += 0.5 * step
    return beta, float(_firth_state(X, y, beta)[2]), ok


def fit(df, y, x, covs):
    sub = df.dropna(subset=[y, x] + covs)
    yy = sub[y].to_numpy(float)
    res = dict(n=len(sub), n_first=int((sub[x] == 1).sum()), events_first=int(sub.loc[sub[x] == 1, y].sum()),
               n_second=int((sub[x] == 0).sum()), events_second=int(sub.loc[sub[x] == 0, y].sum()),
               odds_ratio=np.nan, ci_low=np.nan, ci_high=np.nan, p=np.nan, note="")
    if yy.sum() < MIN_EVENTS or (1 - yy).sum() < MIN_EVENTS:
        return dict(res, note=f"not tested: fewer than {MIN_EVENTS} tumours with or without the event")
    X, names = design(sub, [x] + covs)
    if x not in names:
        return dict(res, note="not tested: the group does not vary")
    j = names.index(x)
    beta, llf, ok1 = _firth(X, yy)
    se = float(np.sqrt(np.linalg.inv(_firth_state(X, yy, beta)[0])[j, j]))
    _, ll0, ok2 = _firth(X, yy, fixed=j)
    return dict(res, odds_ratio=float(np.exp(beta[j])), ci_low=float(np.exp(beta[j] - 1.96 * se)), ci_high=float(np.exp(beta[j] + 1.96 * se)),
                p=float(chi2.sf(max(0.0, 2 * (llf - ll0)), 1)), note="" if (ok1 and ok2) else "Firth fit did not converge")


# ---------------------------------------------------------------------------- data
def load():
    cov = pd.read_csv(FIGURES / "inputs" / "derived" / "covariates.tsv", sep="\t")
    cov["key"] = cov["patient"].map(norm)
    cov = cov.set_index("key")
    grp = pd.read_csv(SOURCE / "tumour_groups.tsv", sep="\t", dtype=str).set_index("patient")
    missing = sorted(set(cov.index) - set(grp.index))
    if missing:
        print(f"WARNING: {len(missing)} current tumours have no MAF and are left out (first: {missing[:5]})")
    d = pd.DataFrame(index=[k for k in cov.index if k in grp.index])
    c = cov.reindex(d.index)
    d["cohort"] = c["cohort"]
    d["chewer"] = pd.to_numeric(grp["chewer"].reindex(d.index), errors="coerce")
    d["group"] = np.where(d["cohort"] != "TW", d["cohort"], np.where(d["chewer"] == 1, "TW chewers", "TW never-chewers"))
    d["age"], d["purity"] = pd.to_numeric(c["Age"], errors="coerce"), pd.to_numeric(c["Tumor_purity"], errors="coerce")
    d["coverage"] = pd.to_numeric(c["Tumor_coverage"], errors="coerce")           # tumour coverage (x)
    d["male"] = c["Sex"].map({"Male": 1.0, "Female": 0.0})
    d["smoker"], d["drinker"] = c["Smoking"].map({"Ever": 1.0, "Never": 0.0}), c["Alcohol"].map({"Ever": 1.0, "Never": 0.0})
    d["site_buccal"], d["site_tongue"] = (c["Primary_site"] == "Buccal").astype(float), (c["Primary_site"] == "Tongue").astype(float)
    d["stage_late"] = c["Tumor_stage"].map({"Late": 1.0, "Early": 0.0})
    d["l2_tmb"] = np.log2(pd.to_numeric(c["TMB"], errors="coerce"))
    msa = pd.read_csv(FIGURES.parent / "Mutational_signature/SPA_MSA/results/OSCC_COSMIC_v3.6/output_tables/OSCC_SBS_COSMIC"
                      / "pruned_attribution_OSCC_SBS_COSMIC_SBS_abs_mutations.csv", index_col=0)
    msa.index = msa.index.map(norm)
    d["l2_apobec"] = np.log2(1 + msa["SBS2"] + msa["SBS13"]).reindex(d.index)          # missing for the four hypermutated tumours
    ps = pd.read_csv(IN / "out" / "OSCC_Figure2.per_sample.tsv", sep="\t", low_memory=False)
    ps["key"] = ps["sample"].map(norm)
    call = ps.set_index("key")["PIK3CA_hit_types"].astype(str).reindex(d.index)
    d["fig2_hotspot"], d["fig2_amplification"] = call.str.contains("Hotspot").astype(float), call.str.contains("Amplification").astype(float)

    m = pd.read_csv(SOURCE / "PIK3CA_mutations.tsv", sep="\t", dtype=str)
    m = m[m["patient"].isin(d.index)]
    other = m[~m["Variant_Classification"].isin(PROTEIN_CHANGING)]["Variant_Classification"].value_counts().to_dict()
    m = m[m["Variant_Classification"].isin(PROTEIN_CHANGING)].copy()
    m["residue"] = pd.to_numeric(m["Protein_position"].astype(str).str.extract(r"^(\d+)")[0], errors="coerce")
    if m["residue"].isna().any():
        stop(f"PIK3CA protein position not readable: {m.loc[m['residue'].isna(), ['patient', 'HGVSp_Short', 'Protein_position']].to_dict('records')}")
    if "Transcript_ID" in m and m["Transcript_ID"].nunique() > 1:
        print(f"WARNING: PIK3CA annotated on more than one transcript: {m['Transcript_ID'].value_counts().to_dict()}")
    m["residue"] = m["residue"].astype(int)
    m["domain"] = m["residue"].map(domain)
    m["hotspot"] = np.where(m["residue"].isin(HOTSPOT_HELICAL), "helical hotspot (E542, E545, Q546)",
                            np.where(m["residue"].isin(HOTSPOT_KINASE), "kinase hotspot (H1047)", ""))
    m["group"] = m["patient"].map(d["group"])
    m["vaf"] = pd.to_numeric(m.get("t_alt_count"), errors="coerce") / pd.to_numeric(m.get("t_depth"), errors="coerce")
    by = m.groupby("patient")
    d["n_mut"] = by.size().reindex(d.index).fillna(0)
    d["any_mut"] = (d["n_mut"] > 0).astype(float)
    for name in ("Kinase", "Helical"):
        d[name.lower()] = by["domain"].apply(lambda s, n=name: float((s == n).any())).reindex(d.index).fillna(0.0)
    d["other_domain"] = ((d["any_mut"] == 1) & (d["kinase"] == 0) & (d["helical"] == 0)).astype(float)
    d["h1047"] = by["residue"].apply(lambda s: float(s.isin(HOTSPOT_KINASE).any())).reindex(d.index).fillna(0.0)
    d["e542_e545"] = by["residue"].apply(lambda s: float(s.isin(HOTSPOT_HELICAL).any())).reindex(d.index).fillna(0.0)
    d["changes"] = by["HGVSp_Short"].apply(lambda s: ";".join(s.astype(str))).reindex(d.index).fillna("")
    return d, m, other


GROUPS = ["TW", "TW chewers", "TW never-chewers", "TCGA", "Mutographs"]
ENDPOINTS = [("kinase", "Kinase-domain mutation"), ("helical", "Helical-domain mutation"), ("h1047", "H1047 hotspot"),
             ("e542_e545", "E542 / E545 / Q546 hotspot"), ("any_mut", "Any missense or in-frame mutation")]


def members(d, g):
    return d[d["cohort"] == "TW"] if g == "TW" else d[d["group"] == g]


def main():
    d, m, other = load()
    m.sort_values(["cohort", "residue", "patient"]).to_csv(OUT / "PIK3CA_mutations_annotated.tsv", sep="\t", index=False)
    d.to_csv(OUT / "PIK3CA_tumour_calls.tsv", sep="\t", index_label="patient")
    # ---- counts
    rows = []
    for g in GROUPS:
        s = members(d, g)
        row = dict(group=g, n_tumours=len(s), mutated=int(s["any_mut"].sum()), kinase=int(s["kinase"].sum()), helical=int(s["helical"].sum()),
                   kinase_and_helical=int(((s["kinase"] == 1) & (s["helical"] == 1)).sum()), other_domain_only=int(s["other_domain"].sum()),
                   H1047=int(s["h1047"].sum()), E542_E545_Q546=int(s["e542_e545"].sum()), more_than_one_mutation=int((s["n_mut"] > 1).sum()),
                   figure2_hotspot_call=int(s["fig2_hotspot"].sum()), figure2_amplification=int(s["fig2_amplification"].sum()),
                   mutated_and_amplified=int(((s["any_mut"] == 1) & (s["fig2_amplification"] == 1)).sum()))
        mm = m[m["patient"].isin(s.index)]
        row["changes"] = "; ".join(f"{k} x{v}" for k, v in mm["HGVSp_Short"].value_counts().items())
        rows.append(row)
    counts = pd.DataFrame(rows)
    counts.to_csv(OUT / "PIK3CA_domain_counts.tsv", sep="\t", index=False)
    # ---- tests
    tests = []
    pairs = [("TW", "TCGA"), ("TW", "Mutographs"), ("TW", "TCGA + Mutographs"), ("TW chewers", "TCGA"), ("TW chewers", "Mutographs"),
             ("TW chewers", "TW never-chewers")]
    for first, second in pairs:
        a = members(d, first)
        b = d[d["cohort"] != "TW"] if second == "TCGA + Mutographs" else members(d, second)
        both = pd.concat([a.assign(x=1.0), b.assign(x=0.0)])
        # 1. among mutated tumours: kinase against helical
        ex = both[(both["kinase"] + both["helical"]) == 1]
        tab = [[int(((ex["x"] == 1) & (ex["kinase"] == 1)).sum()), int(((ex["x"] == 1) & (ex["helical"] == 1)).sum())],
               [int(((ex["x"] == 0) & (ex["kinase"] == 1)).sum()), int(((ex["x"] == 0) & (ex["helical"] == 1)).sum())]]
        odds, p = fisher_exact(tab) if min(sum(tab[0]), sum(tab[1])) > 0 else (np.nan, np.nan)
        tests.append(dict(comparison=f"{first} vs {second}", endpoint="Kinase against helical, among mutated tumours", model="Fisher's exact test (unadjusted)",
                          n=len(ex), n_first=sum(tab[0]), events_first=tab[0][0], n_second=sum(tab[1]), events_second=tab[1][0],
                          odds_ratio=odds, ci_low=np.nan, ci_high=np.nan, p=p,
                          note="events = tumours with a kinase-domain mutation; the others have a helical-domain mutation"))
        # 2. among all tumours: adjusted models
        models = [("Firth logistic, adjusted for " + BASE_TEXT, BASE), ("... and log2 TMB", BASE + ["l2_tmb"]),
                  ("... log2 TMB and APOBEC activity", BASE + ["l2_tmb", "l2_apobec"])]
        for col, label in ENDPOINTS:
            for name, covs in models:
                r = fit(both, col, "x", covs)
                tests.append(dict(comparison=f"{first} vs {second}", endpoint=label + ", among all tumours", model=name, **r))
    t = pd.DataFrame(tests)
    t.to_csv(OUT / "PIK3CA_domain_tests.tsv", sep="\t", index=False)
    # ---- summary
    lines = ["PIK3CA topography by cohort", f"tumours: {d['cohort'].value_counts().to_dict()}",
             f"PIK3CA rows not used (not missense or in-frame): {other}",
             f"domains (residues): {', '.join(f'{n} {a}-{b}' for n, a, b in DOMAINS)}", "",
             counts.drop(columns="changes").to_string(index=False), ""]
    lines += [f"{r['group']}: {r['changes']}" for _, r in counts.iterrows()] + [""]
    show = t[t["p"].notna()].copy()
    for c in ("odds_ratio", "ci_low", "ci_high"):
        show[c] = show[c].map(lambda v: "" if pd.isna(v) else f"{v:.2f}")
    show["p"] = show["p"].map(lambda v: f"{v:.3g}")
    lines.append(show[["comparison", "endpoint", "model", "events_first", "n_first", "events_second", "n_second", "odds_ratio", "ci_low", "ci_high", "p"]].to_string(index=False))
    lines.append(f"\nnot tested: {int(t['p'].isna().sum())} of {len(t)} models (fewer than {MIN_EVENTS} tumours with or without the event)")
    (OUT / "PIK3CA_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
