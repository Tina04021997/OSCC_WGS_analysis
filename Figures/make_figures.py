#!/usr/bin/env python3
"""Put the panels together into the five main figures.

    python make_figures.py            all figures
    python make_figures.py 1 3        only Figures 1 and 3

Every panel is a region of a page drawn earlier: by a module copy in modules/ or by a
new-panel script in panels/.
This script only places them and adds the panel letters; it computes nothing.
Writes out/Figure<N>.pdf and .png. run_main_figures.sh runs every step in order.
"""
import sys

import fitz

import figlib as L
from figlib import Panel, Sheet

M, P = L.MODULES, L.PANELS
COHORT = M / "cohort_overview" / "out" / "figure1_cohort_overview.pdf"
DRIVER = M / "driver_landscape" / "out" / "OSCC_Figure2.main.pdf"
GENOME = M / "genome_architecture" / "out" / "Figure3.pdf"
TERT = M / "genome_architecture" / "tert_comparison" / "out" / "Figure3_TERT.pdf"
SIGNATURE = M / "signatures" / "out" / "Figure4_MSA.pdf"
EXPOSURE = M / "exposures" / "out" / "Figure5_MSA.pdf"
DOSE = M / "dose_response" / "out" / "Figure6_MSA.pdf"
LOCI = M / "copy_number_extended" / "EDF3D_driver_loci.pdf"


def figure1():
    """The mutation burden paradox."""
    s = Sheet("Figure1")
    # cohort page: map and cohort table with the oral-cavity
    # sub-site drawing beside it, ancestry and cohort characteristics, quantitative exposures (the three rows of
    # that page, all under the letter a).
    s.row([Panel(COHORT, (0.0, 0.0, 0.64, 0.427), letter="a"), Panel(COHORT, (0.64, 0.0, 1.0, 0.427))],
          gap_mm=3.0, after_mm=2.0, valign="middle")
    s.row([Panel(COHORT, (0.0, 0.427, 1.0, 0.718))], after_mm=2.0)
    s.row([Panel(COHORT, (0.0, 0.72, 1.0, 1.0))], after_mm=2.0)
    # b: burdens in the three cohorts and in TW chewers / never-chewers (full width)
    s.row([Panel(P / "fig1_b_burden_cohorts_and_chewing.pdf", letter="b")], after_mm=2.0)
    # c: adjusted fold differences; d: genome aberration and SVs; beside d the mean share of each SV class
    # (panels/fig1_panels.py share_panel)
    c, d, share = (Panel(P / "fig1_c_adjusted_fold.pdf", letter="c"), Panel(P / "fig1_d_structural_burden.pdf", letter="d"),
                   Panel(P / "fig1_d_sv_class_shares.pdf"))
    widths = [c.width / L.MM * 1.06, d.width / L.MM * 1.03, share.width / L.MM * 1.03]
    s.row([c, d, share], widths_mm=widths, gap_mm=(s.width / L.MM - 2 * 1.0 - 3 * 3.0 - sum(widths)) / 2, after_mm=0.5, valign="axis")
    return s.save()


def figure2():
    """Distinct mechanisms of driver acquisition."""
    s = Sheet("Figure2")
    s.row([Panel(DRIVER, (0.0, 0.0, 1.0, 0.585), letter="a")], after_mm=2.5)
    s.row([Panel(P / "fig2_b_driver_burden.pdf", letter="b"), Panel(P / "fig2_c_adjusted_driver_frequency.pdf", letter="c"),
           Panel(P / "fig2_d_FAT1_mechanisms.pdf", letter="d")], gap_mm=2.0, after_mm=2.5, valign="axis")
    s.row([Panel(P / "fig2_e_PIK3CA_domains.pdf", letter="e"), Panel(P / "fig2_f_dNdS.pdf", letter="f")], gap_mm=2.0, after_mm=0.5,
          valign="axis")
    return s.save()


def figure3():
    """Betel-associated mutagenesis without a distinct mutational signature."""
    s = Sheet("Figure3")
    s.row([Panel(SIGNATURE, (0.0, 0.0, 1.0, 0.247), letter="a")], after_mm=2.5)
    s.row([Panel(P / "fig3_b_signature_cohort_comparison.pdf", letter="b"), Panel(EXPOSURE, (0.0, 0.292, 0.4285, 0.674), letter="c"),
           Panel(EXPOSURE, (0.4315, 0.292, 0.708, 0.674))],
          gap_mm=2.0, after_mm=2.5, valign="axis")
    # f: the plot and its key are cut apart; the key goes above the plot, so that the x axis is on the line of the row
    top = s.cursor_mm
    # (the simulation plot is drawn taller on the page for this cut, so that plot and key fill the height of the row)
    # (cut coordinates: the x axis has one row of tick labels and a one-line label on this page)
    f_plot, f_key = (Panel(EXPOSURE, (0.722, 0.295, 1.0, 0.5925), letter="f", letter_dx_mm=2.5),
                     Panel(EXPOSURE, (0.85, 0.5935, 1.0, 0.6545), axis=False))
    s.row([Panel(P / "fig3_d_denovo_chewers.pdf", letter="d"), Panel(P / "fig3_e_ID_signatures.pdf", letter="e", letter_dx_mm=2.5), f_plot,
           Panel(P / "fig3_g_clustered_mutagenesis.pdf", letter="g")], gap_mm=1.0, letter_gutter_mm=2.0, after_mm=0.5,
          valign="axis")           # four panels: narrow gutters keep the text of this row at 5 pt
    placed = next(item for item in s.items if item[0] is f_plot)
    room = placed[2] / L.MM - top - f_key.height * placed[3] / L.MM
    if room < 0.5:
        s.notes.append(f"Figure3: the key of panel f does not fit above its plot ({room:.1f} mm)")
    s.place(f_key, placed[1] / L.MM + 10.0 - 3.0, top + max(0.0, room - 1.5), scale=placed[3])      # to the right of the letter
    return s.save()


def figure4():
    """Threshold and dose-dependent consequences of betel exposure."""
    s = Sheet("Figure4")
    s.row([Panel(P / "fig4_a_status_against_dose.pdf", letter="a"), Panel(DOSE, (0.50, 0.25, 1.0, 0.447), letter="b")],
          gap_mm=2.0, after_mm=2.5, valign="axis", fit_axes=True)
    # c: the volcano plots are drawn 20% lower for this page and their note is on the line of the colour key
    # (OSCC_SHORT_VOLCANO=1), so the cut ends higher
    s.row([Panel(EXPOSURE, (0.0, 0.0, 1.0, 0.243), letter="c")], after_mm=2.5)
    # d: FAT1, EPHA2 and the 8p23.2 deletion by dose, with one forest plot (one panel as wide as the page)
    s.row([Panel(P / "fig4_d_dose_alterations.pdf", letter="d")], after_mm=2.5, scale=1.0)
    # e: the 8p23.2 locus (left) and loss by extent in each group (right, with its colour key under it)
    # (the page is drawn with the 8p23.2 row 15% lower for this cut)
    locus, extent = Panel(LOCI, (0.0, 0.6213, 0.775, 1.0), letter="e"), Panel(LOCI, (0.80, 0.6213, 1.0, 0.9591))
    # both are cut from one page at one height, with their titles on one line: placed by their tops, so titles and x axes
    # stay on one line (the axis search took the coloured group marks under the right plot for its axis)
    s.row([locus, extent], gap_mm=2.0, after_mm=0.5, valign="top")
    scale = (s.width - 2 * s.margin - 2.0 * L.MM - 2 * 3.0 * L.MM) / (locus.width + extent.width)
    key = Panel(LOCI, (0.80, 0.4051, 1.0, 0.4880))
    x_extent = (s.margin + 3.0 * L.MM + locus.width * scale + 2.0 * L.MM) / L.MM
    drawn = next(item for item in s.items if item[0] is extent)
    s.place(key, x_extent + 3.0, drawn[2] / L.MM + extent.height * scale / L.MM + 1.0, scale=scale)
    return s.save()


def figure5():
    """TERT promoter mutations and chromosomal instability."""
    s = Sheet("Figure5")
    # a, b, c at their own size, with the rest of the width as gaps. b (the hotspot diagram) is drawn by
    # panels/fig5_panels.py as tall as a and c: its letter and title are at the top of the row and its promoter
    # line is on the line of the x axes of a and c.
    a, b, c = (Panel(P / "fig5_a_TERT_prevalence.pdf", letter="a"), Panel(P / "fig5_b_TERT_hotspots.pdf", letter="b"),
               Panel(P / "fig5_c_TERT_dose.pdf", letter="c"))
    # the promoter line of b is at 0.235 of the height of its page (the x axes of a and c are there too); said here,
    # because the automatic search would take the lower edge of the gene box for the axis
    with fitz.open(b.pdf) as doc:
        b.axis = (1 - 0.235) * doc[0].rect.height - (b.clip.y0 - doc[0].rect.y0)
    widths = [a.width / L.MM, b.width / L.MM, c.width / L.MM]
    gap = (s.width / L.MM - 2 * 1.0 - 3 * 3.0 - sum(widths)) / 2
    s.row([a, b, c], widths_mm=widths, gap_mm=gap, after_mm=3.0, valign="axis")
    # d, e: TERT mutant against wild type inside each cohort (one source region; left = d, right = e)
    top = s.cursor_mm
    s.row([Panel(TERT, (0.0, 0.7555, 1.0, 0.974), letter="d")], after_mm=3.0)
    s.letter("e", 89.0, top)
    # f: other routes to telomere maintenance by TERT status; g: the tumours that have one (the TW effect without and
    # with TERT status in the model is an Extended Data page: panels/out/fig5_ED_cohort_effect_TERT.pdf)
    s.row([Panel(P / "fig5_f_alt_mechanisms.pdf", letter="f"), Panel(P / "fig5_g_mechanism_tumours.pdf", letter="g", axis=False)],
          gap_mm=2.5, after_mm=3.0, scale=1.0, valign="axis")
    # h: copy-number architecture (arm-level gain, loss and LOH by group; pooled GISTIC2 track), cut from the
    # genome architecture page, where it is panel b (Figure 1 has no room)
    s.row([Panel(GENOME, (0.292, 0.008, 1.0, 0.186), letter="h")], after_mm=0.5)
    return s.save()


FIGURES = {"1": figure1, "2": figure2, "3": figure3, "4": figure4, "5": figure5}

if __name__ == "__main__":
    for key in (sys.argv[1:] or list(FIGURES)):
        if key not in FIGURES:
            L.stop(f"no Figure {key}; known: {', '.join(FIGURES)}")
        FIGURES[key]()
