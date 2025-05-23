#!/bin/bash
#
#SBATCH -o job_plink.out
#SBATCH -e job_plink.err
#SBATCH --partition long
#SBATCH --cpus-per-task 2
#SBATCH --mem 50GB

module load plink

VCF=".../4_Variant_Calling/4_Variant_Filtration/cr145_Cg_allScaffolds_snps_filter_1PASSED_DP_filter.vcf.recode.vcf"

plink --vcf ${VCF} --double-id --allow-extra-chr --set-missing-var-ids @:# --remove outliers2.txt --extract Cg_Cr145_plink.prune.in --make-bed --pca --out Cg_Cr145_plink3

