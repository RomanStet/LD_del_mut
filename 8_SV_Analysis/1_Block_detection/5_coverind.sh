#! /bin/bash
#SBATCH -o job_vcftools.out
#SBATCH -e job_vcftools.err
#SBATCH --partition long
#SBATCH --cpus-per-task 2
#SBATCH --mem 50GB

module load vcftools

cd .../7_LD_Analysis/Capsella_grandiflora/

vcftools --vcf cr145_Cg_allScaffolds_snps_filter_1PASSED_DP_filter.vcf.recode.vcf --out .../8_SV_Analysis/1_Block_detection/coverind --depth
