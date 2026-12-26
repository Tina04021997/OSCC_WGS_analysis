#!/usr/bin/env bash
# Main Figures 1 to 5 from the result tables in inputs/ and modules/*/inputs/.
#   bash run_main_figures.sh        (writes out/Figure1.pdf ... out/Figure5.pdf; logs in logs/)
# Order: derived inputs, the module pages and their result tables, the panels, the five figures.
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"            # the project folder: the analysis folders are beside this one
PY="${PYTHON:-python3}"
I="$HERE/inputs"
M=modules
cd "$HERE"
mkdir -p logs out

say() { printf '\n== %s\n' "$*"; }

say "1 derived inputs"
"$PY" build_derived_inputs.py > logs/build_derived_inputs.log     # profiles with TMB = (SBS + indels) / 3,300 Mb
"$PY" build_covariates.py > logs/build_covariates.log             # purity, coverage, ... of the 343 tumours

say "2 module pages and result tables"
export OSCC_NO_PANEL_LETTERS=1 OSCC_SPLIT_PANEL_C=1 OSCC_PANEL_B_LOWER_NOTE=1 OSCC_SHORT_VOLCANO=1    # pages as cut into the main figures
mkdir -p $M/driver_landscape/out
(cd $M/driver_landscape && OSCC_TERT_CALLS="$I/tert/TERT_calls_per_tumour.tsv" "$PY" oncoplot_one_hit.py \
   --status-tw "$I/driver_status/TW_TSG_oncogene_status.csv" --status-tcga "$I/driver_status/TCGA_TSG_oncogene_status.csv" \
   --status-Mutographs "$I/driver_status/Mutograph_TSG_oncogene_status.csv" \
   --profile-tw "$I/profiles/profile_TW_OSCC.txt" --profile-tcga "$I/profiles/profile_TCGA_OSCC.txt" \
   --profile-Mutographs "$I/profiles/profile_Mutograph_OSCC.txt" \
   --oncoplot-module ./oncoplot_TSG_oncogene_seperated_ver.py --output-prefix out/OSCC_Figure2 \
   --panel-b-min-percent 5 --main-figure-only --dpi 600) > logs/driver_landscape.log 2>&1
(cd $M/genome_architecture && OSCC_PRECOLLECTED_DIR="$ROOT/Supplementary_and_Extended_Data/ST9_ST17_figure3_tables/inputs/figure3_inputs" \
     "$PY" make_figure3.py collect --paths mac_paths.json --allow-missing \
   && "$PY" make_figure3.py figure --allow-missing \
   && cd tert_comparison && "$PY" make_figure3_TERT.py --allow-missing) > logs/genome_architecture.log 2>&1
(cd $M/signatures && "$PY" fig4_common.py --refresh-inputs && "$PY" make_figure4.py && "$PY" make_ED7.py) > logs/signatures.log 2>&1
(cd $M/exposures && "$PY" make_figure5.py --refresh-inputs) > logs/exposures.log 2>&1
(cd $M/dose_response && "$PY" make_figure6.py --refresh-inputs) > logs/dose_response.log 2>&1
(cd $M/driver_extended && "$PY" make_EDF2_driver_block.py --refresh-inputs) > logs/driver_extended.log 2>&1      # adjusted driver comparisons (2c)
(cd $M/fat1_audit && "$PY" fat1_robustness_audit.py --refresh-inputs) > logs/fat1_audit.log 2>&1                 # FAT1 definitions (2d)
(cd $M/pik3ca_domains && "$PY" 03_pik3ca_domains.py) > logs/pik3ca_domains.log 2>&1                              # PIK3CA domains (2e)
(cd $M/copy_number_extended && "$PY" make_EDF3BCD_copy_number.py --refresh-inputs) > logs/copy_number_extended.log 2>&1   # 8p23.2 locus (4e)
(cd $M/cohort_overview && "$PY" make_figure1.py) > logs/cohort_overview.log 2>&1
(cd $M/tert_mechanisms && "$PY" alt_telomere_mechanisms.py call && "$PY" make_figure_alt_mechanisms.py) > logs/tert_mechanisms.log 2>&1
unset OSCC_NO_PANEL_LETTERS OSCC_SPLIT_PANEL_C OSCC_PANEL_B_LOWER_NOTE OSCC_SHORT_VOLCANO

say "3 panels"
for n in 1 2 3 4 5; do "$PY" "panels/fig${n}_panels.py" > "logs/fig${n}_panels.log" 2>&1; done

say "4 figures"
"$PY" make_figures.py | tee logs/make_figures.log
