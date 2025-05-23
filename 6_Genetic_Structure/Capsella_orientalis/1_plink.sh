#!/bin/bash
#
#SBATCH --partition fast
#SBATCH --cpus-per-task 2
#SBATCH --mem 20GB

module load plink

VCF=".../4_Variant_Calling/4_Variant_Filtration/cr145_Co_allScaffolds_snps_filter_1PASSED_DP_filter.vcf.recode.vcf"

plink --vcf ${VCF} --double-id --allow-extra-chr --set-missing-var-ids @:# --indep-pairwise 50 10 0.1 --out Co_Cr145_plink

