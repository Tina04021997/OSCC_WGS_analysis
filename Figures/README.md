# Main figures

Scripts that draw Figures 1 to 5 and compute the statistics shown on them.

    bash run_main_figures.sh        # writes out/Figure1.pdf ... out/Figure5.pdf

- `inputs/` and `modules/<name>/inputs/` hold the result tables of folders `00` to `07` (per-tumour calls; not in the
  repository). The header of each script lists the tables it reads; `--refresh-inputs` copies them from the analysis
  folders of the project, which are expected beside this folder.
- `modules/`: one script per page of plots. Each writes its page and its result tables to `out/`.
- `panels/fig<N>_panels.py`: the other panels of Figure N, from the same tables.
- `make_figures.py` places the panels; it computes nothing. `figlib.py`: colours, covariates and model helpers.
  `peak_events.py`: copy-number event of a tumour at a GISTIC2 peak.

The module scripts keep the page names of an earlier outline: `make_figure1.py` cohort page, `oncoplot_one_hit.py`
driver landscape ("Figure 2"), `make_figure3.py` genome architecture, `make_figure4.py` signatures, `make_figure5.py`
exposure associations, `make_figure6.py` dose-response.

| Figure | Panels | Script |
|---|---|---|
| 1 Mutation burden | a | `modules/cohort_overview/make_figure1.py` |
| | b to d | `panels/fig1_panels.py` |
| 2 Drivers | a | `modules/driver_landscape/oncoplot_one_hit.py` |
| | b to f | `panels/fig2_panels.py` (c: models of `modules/driver_extended`; d: `modules/fat1_audit`; e: `modules/pik3ca_domains`; f: dndscv tables of `04_drivers`) |
| 3 Mutational signatures | a | `modules/signatures/make_figure4.py` |
| | b, d, e, g | `panels/fig3_panels.py` (d: extraction table of `modules/signatures/make_ED7.py`) |
| | c, f | `modules/exposures/make_figure5.py` |
| 4 Exposure and dose | a, d | `panels/fig4_panels.py` |
| | b | `modules/dose_response/make_figure6.py` |
| | c | `modules/exposures/make_figure5.py` |
| | e | `modules/copy_number_extended/make_EDF3BCD_copy_number.py` |
| 5 TERT | a, b, c, f, g | `panels/fig5_panels.py` (f, g: calls of `modules/tert_mechanisms`) |
| | d, e | `modules/genome_architecture/tert_comparison/make_figure3_TERT.py` |
| | h | `modules/genome_architecture/make_figure3.py` |

Run with Python 3.9, numpy 1.24, pandas 2.2, scipy 1.13, statsmodels 0.13, matplotlib 3.9 and PyMuPDF 1.23. The
figures use Arial (`modules/signatures/fonts/`, not included).
