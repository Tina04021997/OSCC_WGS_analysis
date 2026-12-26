RECAL_DIR="/path/to/Mutographs_cohort/analysis/RESULTS/RECALIBRATE"

# Create tumor_list.txt
echo -e "sample\tbam" > tumor_list.txt
while read sample; do
    echo -e "${sample}\t${RECAL_DIR}/${sample}_tumor_recal.bam"
done < sample.txt >> tumor_list.txt

# Create normal_list.txt
echo -e "sample\tbam" > normal_list.txt
while read sample; do
    echo -e "${sample}\t${RECAL_DIR}/${sample}_normal_recal.bam"
done < sample.txt >> normal_list.txt
