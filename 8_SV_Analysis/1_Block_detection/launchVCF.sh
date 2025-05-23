#! /bin/bash

module load vcftools

vcftools --vcf .../7_LD_Analysis/Capsella_grandiflora/cr145_Cg_allScaffolds_snps_filter_1PASSED_DP_filter.vcf.recode.vcf --out $1 --chr $2 --from-bp $3 --to-bp $4 --geno-depth
