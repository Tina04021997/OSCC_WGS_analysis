#!/usr/bin/env python3
"""
penalty_check.py -- inspect an MSA 3.0 optimisation output and decide whether the
pipeline-wide "selected" penalty is an outlier driven by one/few poorly identifiable
signatures.

MSA 3.0 writes, for each run, per-mutation-type:
    <output_path>/outputs_optimisation/SIM_<dataset>/<TYPE>/optimal_penalties.csv
    <output_path>/outputs_optimisation/SIM_<dataset>/<TYPE>/selected_penalty_metrics.csv

optimal_penalties.csv:
    ,optimal_weak_penalty,optimal_strong_penalty
    SBS1,0.0030,0.0000
    ...
    average,0.0020,0.0000     <- mean of per-signature optima
    selected,0.0200,0.0000    <- the single penalty MSA actually applies (= MAX of
                                 per-signature optima, dropna)

Because `selected = max(per-signature optimal weak penalties)`, one badly-fit signature
(low Precision/MCC) can force `selected` far above `average`. Adding that signature to
`signatures_to_deprioritise` sets its penalty to NaN in MSA's own selector, dropping it
from the max -> `selected` falls back toward the average.

This script flags that situation and names the culprit signature(s) so the caller can
re-run MSA with them de-prioritised (see gen_penalty_config.py / msa.py rerun).

Usage:
    penalty_check.py --penalties-dir <dir containing optimal_penalties.csv> \
                     [--ratio-threshold 3.0] [--json out.json]
    penalty_check.py --run-dir <MSA output_path> --dataset MY_DATASET \
                     --mutation-type SBS [--ratio-threshold 3.0] [--json out.json]

Exit code: 0 always (this is an advisory check, not a gate). The JSON/`outlier` field
carries the verdict. Use --strict to exit 2 when an outlier is detected.
"""
import argparse
import json
import math
import os
import sys

try:
    import pandas as pd
except ImportError:
    sys.stderr.write("penalty_check.py requires pandas (activate the pipeline conda env).\n")
    raise

SUMMARY_ROWS = ("average", "selected")
# A per-signature fit is "poor" (a plausible culprit) below these metric values.
POOR_PRECISION = 0.5
POOR_MCC = 0.7


def resolve_penalties_dir(args):
    if args.penalties_dir:
        return args.penalties_dir
    if not (args.run_dir and args.dataset and args.mutation_type):
        raise SystemExit("Provide --penalties-dir OR (--run-dir AND --dataset AND --mutation-type).")
    # MSA 3.0 hardcodes the SIM_ prefix on the dataset folder.
    return os.path.join(args.run_dir, "outputs_optimisation",
                        "SIM_" + args.dataset, args.mutation_type)


def _to_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def analyse(penalties_dir, ratio_threshold=3.0, penalty_column="optimal_weak_penalty"):
    pen_path = os.path.join(penalties_dir, "optimal_penalties.csv")
    if not os.path.isfile(pen_path):
        raise SystemExit("optimal_penalties.csv not found at: %s" % pen_path)
    pen = pd.read_csv(pen_path, index_col=0)
    if penalty_column not in pen.columns:
        raise SystemExit("Column %r not in %s (have %s)"
                         % (penalty_column, pen_path, list(pen.columns)))

    selected = _to_float(pen.loc["selected", penalty_column]) if "selected" in pen.index else float("nan")
    average = _to_float(pen.loc["average", penalty_column]) if "average" in pen.index else float("nan")

    per_sig = pen.drop(index=[r for r in SUMMARY_ROWS if r in pen.index], errors="ignore")
    per_sig_vals = {sig: _to_float(v) for sig, v in per_sig[penalty_column].items()}
    finite = {s: v for s, v in per_sig_vals.items() if not math.isnan(v)}

    # culprits = signatures sitting AT the selected (max) penalty
    culprits = sorted([s for s, v in finite.items()
                       if selected == selected and abs(v - selected) < 1e-12])

    # what selected would become if the culprits were dropped from the max
    remaining = {s: v for s, v in finite.items() if s not in culprits}
    selected_without_culprits = max(remaining.values()) if remaining else float("nan")

    ratio = (selected / average) if (average and average > 0) else float("inf")
    is_max_of_scan = culprits and all(abs(v - max(finite.values())) < 1e-12
                                      for v in [selected]) if finite else False

    # outlier verdict: selected is >= ratio_threshold x the average AND a strict subset
    # of signatures sits at that max (i.e. it is not shared by most signatures).
    frac_at_selected = (len(culprits) / len(finite)) if finite else 0.0
    outlier = bool(finite and average == average and selected == selected
                   and ratio >= ratio_threshold and frac_at_selected <= 0.5
                   and selected > average)

    # attach fit metrics for culprits when available
    metrics_path = os.path.join(penalties_dir, "selected_penalty_metrics.csv")
    metrics = {}
    poor_fit = {}
    if os.path.isfile(metrics_path):
        m = pd.read_csv(metrics_path, index_col=0)
        cols = {c.lower(): c for c in m.columns}
        prec_c = cols.get("precision")
        mcc_c = cols.get("mcc")
        for sig in culprits:
            if sig in m.index:
                row = {c: _to_float(m.loc[sig, c]) for c in m.columns}
                metrics[sig] = row
                prec = _to_float(m.loc[sig, prec_c]) if prec_c else float("nan")
                mcc = _to_float(m.loc[sig, mcc_c]) if mcc_c else float("nan")
                poor_fit[sig] = bool((prec == prec and prec < POOR_PRECISION)
                                     or (mcc == mcc and mcc < POOR_MCC))

    return {
        "penalties_dir": penalties_dir,
        "penalty_column": penalty_column,
        "selected": selected,
        "average": average,
        "ratio_selected_over_average": ratio,
        "ratio_threshold": ratio_threshold,
        "outlier": outlier,
        "culprit_signatures": culprits,
        "culprit_fraction": frac_at_selected,
        "selected_if_culprits_deprioritised": selected_without_culprits,
        "per_signature_weak_penalty": per_sig_vals,
        "culprit_metrics": metrics,
        "culprit_poor_fit": poor_fit,
        "recommended_deprioritise": culprits if outlier else [],
    }


def format_summary(res):
    lines = []
    lines.append("MSA penalty check: %s" % res["penalties_dir"])
    lines.append("  selected weak penalty : %s" % res["selected"])
    lines.append("  average  weak penalty : %s" % res["average"])
    r = res["ratio_selected_over_average"]
    lines.append("  selected / average    : %s  (threshold %s)"
                 % ("inf" if r == float("inf") else round(r, 3), res["ratio_threshold"]))
    if res["outlier"]:
        lines.append("  VERDICT: OUTLIER -- selected penalty is inflated by a minority of signatures.")
        lines.append("  culprit signature(s) at the selected penalty: %s"
                     % ", ".join(res["culprit_signatures"]))
        for sig in res["culprit_signatures"]:
            met = res["culprit_metrics"].get(sig, {})
            poor = res["culprit_poor_fit"].get(sig)
            met_str = ", ".join("%s=%s" % (k, round(v, 4) if isinstance(v, float) else v)
                                for k, v in met.items())
            lines.append("    - %s: %s%s" % (sig, met_str,
                                             "  [POOR FIT]" if poor else ""))
        lines.append("  If de-prioritised, selected would fall to: %s"
                     % res["selected_if_culprits_deprioritised"])
        lines.append("  RECOMMENDATION: add %s to signatures_to_deprioritise and re-run MSA."
                     % res["recommended_deprioritise"])
    else:
        lines.append("  VERDICT: OK -- selected penalty is representative; no re-run needed.")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--penalties-dir", help="Dir containing optimal_penalties.csv")
    ap.add_argument("--run-dir", help="MSA output_path (used with --dataset/--mutation-type)")
    ap.add_argument("--dataset", help="MSA dataset name (e.g. MY_DATASET)")
    ap.add_argument("--mutation-type", help="SBS | DBS | ID")
    ap.add_argument("--ratio-threshold", type=float, default=3.0,
                    help="Flag outlier when selected/average >= this (default 3.0)")
    ap.add_argument("--penalty-column", default="optimal_weak_penalty",
                    choices=["optimal_weak_penalty", "optimal_strong_penalty"])
    ap.add_argument("--json", help="Write full JSON report to this path")
    ap.add_argument("--strict", action="store_true",
                    help="Exit 2 when an outlier is detected")
    args = ap.parse_args()

    penalties_dir = resolve_penalties_dir(args)
    res = analyse(penalties_dir, ratio_threshold=args.ratio_threshold,
                  penalty_column=args.penalty_column)
    print(format_summary(res))
    if args.json:
        os.makedirs(os.path.dirname(os.path.abspath(args.json)), exist_ok=True)
        with open(args.json, "w") as fh:
            json.dump(res, fh, indent=2)
        print("\nJSON report -> %s" % args.json)
    if args.strict and res["outlier"]:
        sys.exit(2)


if __name__ == "__main__":
    main()
