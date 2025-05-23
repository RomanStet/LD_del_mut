#! /bin/bash
#SBATCH --partition long
#SBATCH --cpus-per-task 5
#SBATCH --mem 10GB

VF_FOLDER=".../vcf_Dmel/"
LD_ANALYSIS_FOLDER=".../7_LD_Analysis/Drosophila_melanogaster/"

module load gatk4/4.2.6.1

cd ${VF_FOLDER}

gatk VariantsToTable \
-V ZI_allchrom_clean_bi_samples.ann.vcf \
-F CHROM -F POS -F REF -F ALT -GF GT \
-O ${LD_ANALYSIS_FOLDER}ZI_allchrom_clean_bi_samples.table
