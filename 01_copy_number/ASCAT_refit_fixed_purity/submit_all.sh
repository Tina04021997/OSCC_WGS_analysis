#!/bin/bash
# Submit one ASCAT refit job per tumour listed in purity_table.tsv.
# Usage (on the cluster, from the folder that holds this script):
#     bash submit_all.sh /path/to/the/folder/with/the/pipeline/LogR/and/BAF/files
# Add sample names after the folder to submit only those:   bash submit_all.sh /path PD53764_A HNC4012_A
set -eo pipefail
IN=${1:?give the folder that holds <sample>_tumor_tumourLogR.txt and the other three files}; shift || true
OUT=/path/to/OSCC_project/ASCAT_rerun
CODE=$(cd "$(dirname "$0")" && pwd)
DB=/path/to/pipeline_resources/Databases/GRCh38/ASCAT/WGS/hg38
for f in "$DB/GC_Correction/GC_G1000_hg38.txt" "$DB/RT_Correction/RT_G1000_hg38.txt" "$CODE/refit_one.R" "$CODE/refit_job.sh" "$CODE/purity_table.tsv"; do
  [ -s "$f" ] || { echo "missing: $f"; exit 1; }
done
# check every input before anything is submitted
bad=0
while IFS=$'\t' read -r s rho base spread note; do
  [ "$s" = sample ] && continue
  if [ $# -gt 0 ] && ! printf '%s\n' "$@" | grep -qx "$s"; then continue; fi
  for x in tumourLogR tumourBAF normalLogR normalBAF; do
    [ -s "$IN/${s}_tumor_${x}.txt" ] || { echo "missing input: $IN/${s}_tumor_${x}.txt"; bad=1; }
  done
done < "$CODE/purity_table.tsv"
[ $bad -eq 0 ] || { echo "nothing submitted"; exit 1; }
mkdir -p "$OUT/logs"
while IFS=$'\t' read -r s rho base spread note; do
  [ "$s" = sample ] && continue
  if [ $# -gt 0 ] && ! printf '%s\n' "$@" | grep -qx "$s"; then continue; fi
  sbatch -J "ascat_$s" -A SLURM_ACCOUNT -p platinum -q SLURM_QOS -N 1 -n 1 -c 2 --mem=32G -t 4:00:00 \
    -o "$OUT/logs/${s}_%j.out" "$CODE/refit_job.sh" "$s" "$rho" "$base" "$spread" "$IN" "$OUT" "$CODE" < /dev/null
done < "$CODE/purity_table.tsv"
echo "outputs: $OUT/<sample>/   logs: $OUT/logs/"
