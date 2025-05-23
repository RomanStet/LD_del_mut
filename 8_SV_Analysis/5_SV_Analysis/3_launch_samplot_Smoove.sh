#!/bin/bash
#SBATCH --time 00-12:00
#SBATCH --cpus-per-task 2
#SBATCH --mem 3GB

module load samplot/1.3.0

BAMFOLDER=".../3_Mapping/"
VCFFOLDER=".../8_SV_Analysis/3_SV_calling_Delly/"
MATCHSVFOLDER=".../8_SV_Analysis/5_SV_Analysis/"
IDFOLDER=".../Accession_SRA_Number/"

for i in $(seq 1 8)
do
    cd ${MATCHSVFOLDER}match_SV_Cg${i}
    files_match_SV_IND=($(find -name '*smoove_filter.txt'))
    for j in "${files_match_SV_IND[@]}"
    do
        block=$(echo "$j" | cut -d _ -f 5)
        mkdir ${MATCHSVFOLDER}match_SV_Cg${i}/block_${block}_samplot_smoove
        cd ${MATCHSVFOLDER}match_SV_Cg${i}/block_${block}_samplot_smoove
        file_match_SV="Cg${i}_SV_PASS_block_${block}_smoove_filter.txt"
        start=$(sed '1d' ${MATCHSVFOLDER}match_SV_Cg${i}/${file_match_SV} | cut -d$'\t' -f13 | grep -Eo '[0-9]+' | sort -rn | tail -n 1)
        end=$(sed '1d' ${MATCHSVFOLDER}match_SV_Cg${i}/${file_match_SV} | cut -d$'\t' -f16 | grep -Eo '[0-9]+' | sort -rn | head -n 1)
        start_plot=`echo "$start - ($end - $start)/4" | bc -l | cut -d'.' -f1`
        end_plot=`echo "$end + ($end - $start)/4" | bc -l | cut -d'.' -f1`

        (cat ${MATCHSVFOLDER}match_SV_Cg${i}/Cg${i}_SV_PASS_no_block_${block}_smoove_list_IND.txt; echo) | while read line
        do
            ID=${line}
            SRA=$(grep 'Cg' ${IDFOLDER}ID_ind | grep "$(printf '\t')${ID}$(printf '\t')" | awk '{print $2}')
            samplot plot \
            --vcf ${VCFFOLDER}${ID}_results/${ID}.vcf.gz \
            -n ${ID} \
            -o ${i}_no_block_${block}_${start}_${end}_${ID}.png \
            -c SCF_${i} \
            -s ${start_plot} \
            -e ${end_plot} \
            -b ${BAMFOLDER}${SRA}.fastq.gz.sorted_duplMarked_readgroup.bam
        done

        (cat ${MATCHSVFOLDER}match_SV_Cg${i}/Cg${i}_SV_PASS_block_${block}_smoove_list_IND.txt; echo) | while read line
        do
            ID=${line}
            SRA=$(grep 'Cg' ${IDFOLDER}ID_ind | grep "$(printf '\t')${ID}$(printf '\t')" | awk '{print $2}')
            samplot plot \
            --vcf ${VCFFOLDER}${ID}_results/${ID}.vcf.gz \
            -n ${ID} \
            -o ${i}_block_${block}_${start}_${end}_${ID}.png \
            -c SCF_${i} \
            -s ${start_plot} \
            -e ${end_plot} \
            -b ${BAMFOLDER}${SRA}.fastq.gz.sorted_duplMarked_readgroup.bam
        done
    cd ..
    done
done

