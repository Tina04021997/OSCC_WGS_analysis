#!/usr/bin/env python3
"""Shared code of the figures: style, module loading and page composition.

Style: Arial, 5-6 pt text, 0.5 pt axes, cohort colours
TW #2B7CD7, TW never-chewers #8FBBEA, TCGA #1B946A, Mutographs #AC6009, filled boxes, stars
above full brackets.

Composition: a figure is a page (183 mm wide) on which panels are placed. A panel is a
region of a PDF page: either a page drawn by one of the module copies in modules/ or a
new panel drawn by a script in panels/.
The region is trimmed to its ink and copied as vector graphics (text stays text); the panel
letter is added here, so the same panel can carry a different letter in another figure.

Tumour coverage: a covariate of the burden models of Figure 1 only. With OSCC_COVERAGE=1 the
panel scripts of Figures 2-5 are run a second time on the sensitivity copies (modules_coverage/),
with coverage in every adjusted model, and write to panels/out_coverage/.
"""
from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path

import fitz                      # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
INPUTS = HERE / "inputs"
COVERAGE = os.environ.get("OSCC_COVERAGE") == "1"       # sensitivity run: coverage in every adjusted model
MODULES = HERE / ("modules_coverage" if COVERAGE else "modules")
PANELS = HERE / "panels" / ("out_coverage" if COVERAGE else "out")
OUT = HERE / "out"
FONTS = MODULES / "signatures" / "fonts"

MM = 72.0 / 25.4                 # points per millimetre
PAGE_W_MM = 183.0                # two-column width
PAGE_MAX_H_MM = 247.0            # tallest page a journal figure may take
LETTER_PT = 9.0

GROUPS = ["TW chewers", "TW never-chewers", "TCGA", "Mutographs"]
GROUP_SHORT = {"TW chewers": "TW-C", "TW never-chewers": "TW-N", "TCGA": "TCGA", "Mutographs": "Mut"}
GROUP_COLOUR = {"TW chewers": "#2B7CD7", "TW never-chewers": "#8FBBEA", "TCGA": "#1B946A", "Mutographs": "#AC6009"}
COHORTS = ["TW", "TCGA", "Mutographs"]
COHORT_COLOUR = {"TW": "#2B7CD7", "TCGA": "#1B946A", "Mutographs": "#AC6009"}
DOSE_GROUPS = ["Never", "T1", "T2", "T3"]
DOSE_COLOUR = {"Never": "#BDBDBD", "T1": "#F1C9B8", "T2": "#D98568", "T3": "#B5443F"}
C_BETEL, C_TOBACCO, C_ALCOHOL = "#B5443F", "#7A4A2A", "#5C4A9C"
ADJ_NOTE_COVERAGE = "Adjusted for age, sex, tumour purity, coverage, smoking, alcohol, primary site and stage"   # Figure 1
ADJ_NOTE = ADJ_NOTE_COVERAGE if COVERAGE else "Adjusted for age, sex, tumour purity, smoking, alcohol, primary site and stage"
_BREAK = "coverage, " if COVERAGE else "purity, "
ADJ_NOTE_2 = ADJ_NOTE.replace(_BREAK, _BREAK.rstrip() + "\n")       # the same note on two lines
HYPERMUTATORS = ("TCGA-F7-A624", "TCGA-D6-6516", "PD52703", "PD54138")


def stop(message: str) -> None:
    sys.exit("STOPPED: " + message)


# ------------------------------------------------------------------ matplotlib style
def use_style():
    """The font block and line widths of the figures. Returns pyplot."""
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    for ttf in sorted(FONTS.glob("*.ttf")):
        font_manager.fontManager.addfont(str(ttf))
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.cal": "Arial:italic",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "font.size": 5.5, "axes.labelsize": 5.5, "axes.titlesize": 5.8,
        "xtick.labelsize": 5.2, "ytick.labelsize": 5.2, "legend.fontsize": 5.2,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2, "ytick.major.size": 2, "xtick.minor.size": 0, "ytick.minor.size": 0,
        "lines.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False,
        "savefig.facecolor": "white", "figure.facecolor": "white", "axes.labelpad": 2.0,
    })
    found = font_manager.findfont(font_manager.FontProperties(family=["sans-serif"]))
    if "arial" not in Path(found).name.lower():
        stop(f"Arial not found (matplotlib resolved {found}); check {FONTS}")
    return plt


def mpl_ticker():
    import matplotlib.ticker
    return matplotlib.ticker


def offset_points(fig, dx: float, dy: float):
    """A transform that moves by (dx, dy) points; add it to another transform."""
    from matplotlib.transforms import ScaledTranslation
    return ScaledTranslation(dx / 72.0, dy / 72.0, fig.dpi_scale_trans)


def ital(gene: str) -> str:
    """Gene symbol in italics inside a plain label. \\mathcal is set to Arial italic in use_style(): with \\mathit
    matplotlib draws the digits of a symbol (FAT1, TP53) upright."""
    return f"$\\mathcal{{{gene}}}$"


def plain_log_axis(axis) -> None:
    """Tick labels of a log axis as plain numbers (0.1, 1, 10, 1,000), not powers of ten: the exponents of
    powers of ten are drawn under 5 pt. No minor ticks."""
    import matplotlib as mpl
    axis.set_major_locator(mpl.ticker.LogLocator(base=10, numticks=12))
    axis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}"))
    axis.set_minor_locator(mpl.ticker.NullLocator())


def stars(p: float) -> str:
    if p is None or not np.isfinite(p):
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def p_text(p: float) -> str:
    if not np.isfinite(p):
        return "n.t."
    if p < 0.001:
        exponent = int(np.floor(np.log10(p)))
        return f"{p / 10 ** exponent:.1f} × 10$^{{{exponent}}}$"
    return f"{p:.3f}" if p < 0.01 else f"{p:.2f}"


def holm(p) -> np.ndarray:
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    ok = np.where(np.isfinite(p))[0]
    order = ok[np.argsort(p[ok])]
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (len(order) - rank) * p[i])
        out[i] = min(1.0, running)
    return out


def bh(p) -> np.ndarray:
    p = np.asarray(p, float)
    out = np.full(len(p), np.nan)
    ok = np.where(np.isfinite(p))[0]
    if len(ok) == 0:
        return out
    order = ok[np.argsort(p[ok])]
    scaled = p[order] * len(order) / np.arange(1, len(order) + 1)
    out[order] = np.minimum(1.0, np.minimum.accumulate(scaled[::-1])[::-1])
    return out


def brackets(ax, pairs, y_top, step_pt=5.0, size=5.5):
    """Stars above full brackets. pairs: (x1, x2, text), drawn bottom-up from y_top (axes
    fraction 1 = top of the axes); each bracket takes step_pt points."""
    from matplotlib.transforms import blended_transform_factory, ScaledTranslation
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    for level, (x1, x2, text) in enumerate(sorted(pairs, key=lambda q: abs(q[1] - q[0]))):
        shift = ScaledTranslation(0, (y_top + level * step_pt) / 72.0, ax.figure.dpi_scale_trans)
        ax.plot([x1, x2], [1.0, 1.0], transform=trans + shift, color="black", lw=0.5, clip_on=False, solid_capstyle="butt")
        ax.plot([x1, x2], [1.0, 1.0], transform=trans + shift, color="black", ls="none", marker=3, ms=1.6, mew=0.5,
                clip_on=False)                       # the two feet of the bracket (marker 3: a tick pointing down)
        ax.text((x1 + x2) / 2, 1.0, text, transform=trans + ScaledTranslation(0, (y_top + level * step_pt - 1.8) / 72.0,
                                                                              ax.figure.dpi_scale_trans),
                ha="center", va="bottom", fontsize=size, clip_on=False)


def filled_boxes(ax, groups, colours, positions=None, width=0.62, points=True, seed=1, point_size=1.6):
    """Filled boxes (median line, whiskers to the extremes within 1.5 IQR) with the points."""
    import matplotlib.colors as mcolors
    rng = np.random.default_rng(seed)
    positions = list(range(len(groups))) if positions is None else list(positions)
    for x, values, colour in zip(positions, groups, colours):
        values = np.asarray(values, float)
        values = values[np.isfinite(values)]
        if len(values) == 0:
            continue
        face = mcolors.to_rgba(colour, 0.55)
        ax.boxplot([values], positions=[x], widths=width, patch_artist=True, showfliers=False,
                   boxprops=dict(facecolor=face, edgecolor=colour, linewidth=0.6),
                   medianprops=dict(color="black", linewidth=0.9), whiskerprops=dict(color=colour, linewidth=0.6),
                   capprops=dict(color=colour, linewidth=0.6))
        if points:
            ax.scatter(x + rng.uniform(-width * 0.32, width * 0.32, len(values)), values, s=point_size, color=colour,
                       alpha=0.55, linewidths=0, zorder=3)


def save_panel(fig, name: str, dpi: int = 300) -> Path:
    PANELS.mkdir(parents=True, exist_ok=True)
    path = PANELS / f"{name}.pdf"
    fig.savefig(path, dpi=600)                  # 600 dpi for the few rasterised layers (points of the box plots)
    fig.savefig(PANELS / f"{name}.png", dpi=dpi)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return path


# ------------------------------------------------------------------ module copies
def load_module(folder: str, file: str, name: str | None = None):
    """Import one of the module copies in modules/ (its inputs are checked when it loads)."""
    path = MODULES / folder / file
    if not path.exists():
        stop(f"module not found: {path}")
    name = name or f"oscc_{folder}_{Path(file).stem}"
    if name in sys.modules:
        return sys.modules[name]
    saved_argv, sys.argv = sys.argv, [str(path)]
    sys.path.insert(0, str(path.parent))
    try:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
    finally:
        sys.argv = saved_argv
    return module


# ------------------------------------------------------------------ page composition
class Panel:
    """A region of a source PDF page. clip = (x0, y0, x1, y1) as fractions of the page, from the
    top left corner; the region is then trimmed to its ink."""

    def __init__(self, pdf, clip=(0, 0, 1, 1), page=0, letter="", trim=True, pad_pt=1.0, axis=None, letter_at_content=False,
                 letter_dx_mm=0.0):
        self.pdf = Path(pdf)
        self.letter_dx = letter_dx_mm * MM              # letter moved to the right of its usual place (away from the panel on its left)
        if not self.pdf.exists():
            stop(f"panel source not found: {self.pdf}")
        self.page_number, self.letter = page, letter
        self.letter_at_content = letter_at_content      # letter at the top of the panel itself, not of its row (a low panel in a tall row)
        with fitz.open(self.pdf) as doc:
            page_rect = doc[page].rect
            rect = fitz.Rect(page_rect.x0 + clip[0] * page_rect.width, page_rect.y0 + clip[1] * page_rect.height,
                             page_rect.x0 + clip[2] * page_rect.width, page_rect.y0 + clip[3] * page_rect.height)
            if trim:
                pix = doc[page].get_pixmap(clip=rect, dpi=144, colorspace=fitz.csGRAY, alpha=False)
                image = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width)
                ink = image < 250
                if not ink.any():
                    stop(f"empty panel region {clip} in {self.pdf}")
                rows, cols = np.where(ink.any(axis=1))[0], np.where(ink.any(axis=0))[0]
                scale = 72.0 / 144.0
                rect = fitz.Rect(max(rect.x0, rect.x0 + cols[0] * scale - pad_pt), max(rect.y0, rect.y0 + rows[0] * scale - pad_pt),
                                 min(rect.x1, rect.x0 + (cols[-1] + 1) * scale + pad_pt),
                                 min(rect.y1, rect.y0 + (rows[-1] + 1) * scale + pad_pt))
        self.clip = rect
        self.width, self.height = rect.width, rect.height       # points
        self.axis = self._x_axis(axis)                          # x axis line, points below the top of the region (None: not found)

    def _x_axis(self, axis):
        """Where the x axis of the panel is: the lowest long horizontal line of the region (the bottom
        spine of its lowest plot). `axis`: None = find it, False = the panel has none, a number = the
        position given as a fraction of the region height. Used by Sheet.row(valign="axis")."""
        if axis is False:
            return None
        if axis is not None:
            return float(axis) * self.height
        with fitz.open(self.pdf) as doc:
            pix = doc[self.page_number].get_pixmap(clip=self.clip, dpi=288, colorspace=fitz.csGRAY, alpha=False)
        image = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width) < 190
        need = max(20, int(0.22 * pix.width))
        for row in range(pix.height - 1, -1, -1):
            line = image[row]
            if line.sum() < need:
                continue
            edges = np.flatnonzero(np.diff(np.concatenate(([0], line.astype(np.int8), [0]))))
            runs = edges[1::2] - edges[::2]                         # several plots side by side: their axes add up
            if runs[runs >= max(8, int(0.05 * pix.width))].sum() >= need:
                return (row + 0.5) * 72.0 / 288.0
        return None


class Sheet:
    """One figure page. Panels are added in rows from the top; the page is as tall as its rows."""

    def __init__(self, name: str, margin_mm: float = 1.0):
        self.name, self.margin = name, margin_mm * MM
        self.width = PAGE_W_MM * MM
        self.y = self.margin
        self.items = []               # (panel, x, y, scale, letter_dx, letter_dy)
        self.letters = []             # (text, x, y): letters added by hand, for a second letter inside one source region
        self.notes = []

    def row(self, panels, widths_mm=None, gap_mm=2.5, after_mm=2.5, letter_gutter_mm=3.0, letter_drop_mm=0.0,
            valign="top", scale=None, x_mm=None, fit_axes=False):
        """Place panels side by side. widths_mm: content width of each panel (None = all panels at
        one common scale that fills the page width; `scale` fixes that scale instead).
        Every panel keeps a gutter on its left for the letter."""
        gutter, gap = letter_gutter_mm * MM, gap_mm * MM
        usable = self.width - 2 * self.margin - gap * (len(panels) - 1) - gutter * len(panels)
        if fit_axes and all(p.axis for p in panels):
            # panels of different build: each at the scale that puts its x axis at the same distance from its top
            weights = [1.0 / p.axis for p in panels]
            common = usable / sum(p.width * w for p, w in zip(panels, weights))
            scales = [common * w for w in weights]
        elif widths_mm is None:
            common = usable / sum(p.width for p in panels) if scale is None else scale
            scales = [common] * len(panels)
        else:
            scales = [w * MM / p.width for p, w in zip(panels, widths_mm)]
        for p, s in zip(panels, scales):
            if s < 0.80 or s > 1.25:
                self.notes.append(f"{self.name}: panel {p.letter or '?'} placed at scale {s:.2f}")
        if valign == "axis":                    # x axes of the panels on one line; a panel without an axis is centred
            lines = [p.axis * s if p.axis is not None else None for p, s in zip(panels, scales)]
            level = max([v for v in lines if v is not None], default=0.0)
            drops = [level - v if v is not None else None for v in lines]
            height = max(d + p.height * s for d, p, s in zip(drops, panels, scales) if d is not None) if level else \
                max(p.height * s for p, s in zip(panels, scales))
            drops = [d if d is not None else max(0.0, (height - p.height * s) / 2) for d, p, s in zip(drops, panels, scales)]
            height = max(d + p.height * s for d, p, s in zip(drops, panels, scales))
        else:
            height = max(p.height * s for p, s in zip(panels, scales))
            drops = [0 if valign == "top" else (height - p.height * s) / (2 if valign == "middle" else 1) for p, s in zip(panels, scales)]
        x = self.margin if x_mm is None else x_mm * MM
        for p, s, drop in zip(panels, scales, drops):
            top = self.y + drop
            self.items.append((p, x + gutter, top, s, x, (top if p.letter_at_content else self.y) + letter_drop_mm * MM))   # letters on one line, at the top of the row
            if valign == "axis":
                self.notes.append(f"{self.name}: panel {p.letter or '?'} x axis at {p.axis * s / MM if p.axis is not None else float('nan'):.1f} mm, "
                                  f"moved down {drop / MM:.1f} mm")
            x += gutter + p.width * s + gap
        used = x - gap
        if used > self.width - self.margin + 0.5:
            self.notes.append(f"{self.name}: a row is {((used - self.width + self.margin) / MM):.1f} mm wider than the page")
        self.y += height + after_mm * MM
        return height / MM

    def space(self, mm: float) -> None:
        self.y += mm * MM

    def place(self, panel, x_mm: float, y_mm: float, scale: float = 1.0, letter_gutter_mm: float = 3.0):
        """One panel at a fixed position (top left corner of its letter gutter, from the top left corner of the page).
        For a panel that sits beside or under a row. Returns the placed (width, height) in mm."""
        x, y = x_mm * MM, y_mm * MM
        self.items.append((panel, x + letter_gutter_mm * MM, y, scale, x, y))
        if scale < 0.80 or scale > 1.25:
            self.notes.append(f"{self.name}: panel {panel.letter or '?'} placed at scale {scale:.2f}")
        self.y = max(self.y, y + panel.height * scale)
        return panel.width * scale / MM, panel.height * scale / MM

    @property
    def cursor_mm(self) -> float:
        return self.y / MM

    def letter(self, text: str, x_mm: float, y_mm: float) -> None:
        """A panel letter at a fixed position (top left corner of the letter, from the top left corner of the page)."""
        self.letters.append((text, x_mm * MM, y_mm * MM))

    def save(self, dpi: int = 600) -> Path:
        OUT.mkdir(parents=True, exist_ok=True)
        height = self.y - 0 + self.margin * 0.2
        doc = fitz.open()
        page = doc.new_page(width=self.width, height=height)
        sources = {}
        for panel, x, y, scale, lx, ly in self.items:
            src = sources.setdefault(panel.pdf, fitz.open(panel.pdf))
            target = fitz.Rect(x, y, x + panel.width * scale, y + panel.height * scale)
            page.show_pdf_page(target, src, panel.page_number, clip=panel.clip)
            if panel.letter:
                page.insert_text((lx + panel.letter_dx, ly + LETTER_PT * 0.78), panel.letter, fontsize=LETTER_PT, fontname="ArialBold",
                                 fontfile=str(FONTS / "Arial Bold.ttf"), color=(0, 0, 0))
        for text, lx, ly in self.letters:
            page.insert_text((lx, ly + LETTER_PT * 0.78), text, fontsize=LETTER_PT, fontname="ArialBold",
                             fontfile=str(FONTS / "Arial Bold.ttf"), color=(0, 0, 0))
        pdf = OUT / f"{self.name}.pdf"
        doc.save(pdf, garbage=4, deflate=True)
        page.get_pixmap(dpi=dpi, alpha=False).save(OUT / f"{self.name}.png")
        doc.close()
        for src in sources.values():
            src.close()
        height_mm = height / MM
        print(f"{self.name}: {PAGE_W_MM:.0f} x {height_mm:.1f} mm -> {pdf}")
        if height_mm > PAGE_MAX_H_MM:
            self.notes.append(f"{self.name}: page is {height_mm:.0f} mm tall (limit {PAGE_MAX_H_MM:.0f} mm)")
        for note in self.notes:
            print("  NOTE " + note)
        return pdf


def grid_preview(pdf, target, page=0, dpi=110):
    """PNG of a source page with a 10 x 10 grid (fractions of the page), to choose panel regions."""
    with fitz.open(pdf) as doc:
        p = doc[page]
        shape = p.new_shape()
        for k in range(1, 20):
            f = k / 20
            width = 0.5 if k % 2 == 0 else 0.2
            shape.draw_line((p.rect.width * f, 0), (p.rect.width * f, p.rect.height))
            shape.draw_line((0, p.rect.height * f), (p.rect.width, p.rect.height * f))
            shape.finish(color=(1, 0, 0), width=width)
            if k % 2 == 0:
                shape.insert_text((p.rect.width * f + 1, 8), f"{f:.1f}", fontsize=7, color=(1, 0, 0))
                shape.insert_text((1, p.rect.height * f - 1), f"{f:.1f}", fontsize=7, color=(1, 0, 0))
        shape.commit()
        p.get_pixmap(dpi=dpi, alpha=False).save(target)


# ------------------------------------------------------------------ per-tumour table
def norm_id(value) -> str:
    import re
    name = str(value).strip()
    name = {"HNC4041_2": "HNC4041", "HNC4046_2": "HNC4046"}.get(name, name)
    return re.sub(r"_A$", "", name)


# covariates of the adjusted models of Figures 2-5 (coverage only in the sensitivity run)
COVS = (["age", "male", "purity"] + (["coverage"] if COVERAGE else [])
        + ["smoking", "alcohol", "site_buccal", "site_tongue", "stage_late"])


def tumour_table(drop_hypermutators: bool = False):
    """One row per tumour (343): cohort, group (TW split by chewing), the covariates as numbers
    (COVS and tumour coverage), TMB and log10 TMB. Source: inputs/derived/covariates.tsv
    (build_covariates.py) and the chewing column R_CHEWEVER_MOD of the TW profile."""
    import pandas as pd
    cov = pd.read_csv(INPUTS / "derived" / "covariates.tsv", sep="\t")
    cov.index = cov["patient"].map(norm_id)
    if cov.index.duplicated().any() or "HNC3844" in cov.index:
        stop("covariate table: duplicated patients or HNC3844")
    d = pd.DataFrame(index=cov.index)
    d["cohort"] = cov["cohort"].replace({"Mutograph": "Mutographs"})
    d["age"] = pd.to_numeric(cov["Age"], errors="coerce")
    d["male"] = cov["Sex"].map({"Male": 1.0, "Female": 0.0})
    d["purity"] = pd.to_numeric(cov["Tumor_purity"], errors="coerce")
    d["coverage"] = pd.to_numeric(cov["Tumor_coverage"], errors="coerce")
    d["smoking"] = cov["Smoking"].map({"Ever": 1.0, "Never": 0.0})
    d["alcohol"] = cov["Alcohol"].map({"Ever": 1.0, "Never": 0.0})
    d["site_buccal"] = (cov["Primary_site"] == "Buccal").astype(float)
    d["site_tongue"] = (cov["Primary_site"] == "Tongue").astype(float)
    d["stage_late"] = cov["Tumor_stage"].map({"Late": 1.0, "Early": 0.0})
    d["tmb"] = pd.to_numeric(cov["TMB"], errors="coerce")
    d["log_tmb"] = np.log10(d["tmb"])
    tw = pd.read_csv(INPUTS / "profiles" / "profile_TW_OSCC.txt", sep="\t", low_memory=False)
    chew = pd.to_numeric(tw.set_index(tw["Patient"].map(norm_id))["R_CHEWEVER_MOD"], errors="coerce")
    d["chewer"] = chew.reindex(d.index)
    if d.loc[d.cohort == "TW", "chewer"].isna().any() or set(chew.index) != set(d.index[d.cohort == "TW"]):
        stop("chewing status missing for a TW tumour")
    d["group"] = d["cohort"]
    d.loc[d.cohort == "TW", "group"] = d.loc[d.cohort == "TW", "chewer"].map({1.0: "TW chewers", 0.0: "TW never-chewers"})
    if d["group"].value_counts().to_dict() != {"Mutographs": 127, "TCGA": 104, "TW chewers": 93, "TW never-chewers": 19}:
        stop(f"unexpected group sizes {d['group'].value_counts().to_dict()}")
    if drop_hypermutators:
        d = d[~d.index.isin(HYPERMUTATORS)]
    return d
