

# Coalescent simulations

Scripts to run the coalescent simulations with neutral mutations and compute linkage disequilibrium between them.  

## `Coalescent_Simulations/`

* `1_make_param.sbatch`: generates a text file with all parameter values for the coalescent simulations with msprime. The different paramter values are in columns and each line is a simulation replicate.
* `2_launch_msprime.sh`: lauches the file `run_msprime.py` which calls the msprime function `sim_ancestry` that generates a tree for each simulation replicate and places mutations along that tree with the msprime function `sim_mutations` and is outputed as a `.trees` file.
* `3_trees_to_vcf.py`: converts `.trees` files into `.vcf` files.
* `4_vcf_to_tab.sh`: converts `.vcf` files into tables with format `.tsv` that can be accessed with an R script.
* `5_launch_genotypes_to_LD_same_freq.sh`, `5_launch_genotypes_to_LD_MAF.sh`, `5_launch_genotypes_to_LD_same_freq_mis_0p1.sh`, `5_launch_genotypes_to_LD_same_freq_sqrt.sh` and `5_launch_genotypes_to_LD_diff_freq_frA_0.sh`: launch R scripts `genotypes_to_LD_same_freq.R`, `genotypes_to_LD_MAF.R`, `genotypes_to_LD_same_freq_mis_0p1.R`, `genotypes_to_LD_same_freq_sqrt.R` and `genotypes_to_LD_diff_freq_frA_0.R` which compute LD and other two-locus moments between derived mutations belonging to different frequency classes and outputs them in a text file where each column is a different variable and each line is a different frequency class.

To run the analysis correctly, scripts should be executed in the order indicated by the number in their file name. 

# Genomic analysis

Scripts for the analysis of the linkage disequilibrium between deleterious mutations in 182 *Capsella grandiflora* individuals of a Greek population (data from Josephs *et al.*, 2015), in 33 *Capsella orientalis individuals* (data from Agren *et al.*, 2014; Huang *et al.*, 2018; Kryvokhyzha *et al.*, 2019) and in 190 *Drosophila melanogaster* individuals from a Zambian population (same data used in Sandler et *al.*, 2021; available at [FlyBase](https://flybase.org/)). The list of accessions can be found in `Accession_SRA_Number/ID_ind` for *Capsella grandiflora* and *C. orientalis individuals* and in `Accession_SRA_Number/names.txt` for *D. melanogaster*.

To run the analysis correctly, shell scripts should be executed in the order indicated by the number in their file name. 

To run the scripts in `3_Mapping/` the file `picard.jar` (available [here](https://github.com/broadinstitute/picard/releases/tag/3.0.0)) needs to be added in `Picard/`.

To run the scripts in `3_Mapping/`, `4_Variant_Calling/` and `5_Building_Sift_DB/` the reference genome Cr145 of *Capsella rubella* `Cr145.fasta` needs to be added to `Reference_genome/`.

To run the scripts in `5_Building_Sift_DB/` the annotation of the reference genome of *Capsella rubella* `Cr145.gff` needs to be added to `Reference_genome/` and the protein database `uniref100.fasta` (available [here](https://www.uniprot.org/help/downloads)) to `Protein_DB/`.

To run the scripts in `7_LD_Analysis/Drosophila_melanogaster/with_outgroup/` the .fasta sequence of each chromosome *chrom* of *Drosophila melanogaster* `dmel-chrom-chromosome-r5.57.fasta` (used in Sandler *et al.*, 2021) and the fasta sequence of all chromosomes of *Drosophila yakuba* `dyak-all-chromosome-r1.3.fasta` need to be added to `Reference_genome/`. All sequences can be downloaded from [FlyBase](https://flybase.org/).

To run the scripts in `7_LD_Analysis/Capsella_grandiflora/` and `7_LD_Analysis/Capsella_orientalis/` the sequence of *Neslia paniculata* needs to be added to `Neslia_sequence/` and the SNP calls for 190 Zambian accessions of *D. melanogaster* (used in Sandler *et al.*, 2021 and can be downloaded at https://zenodo.org/records/4895505) `VCF ZI_allchrom_clean_bi_samples.ann.vcf` needs to be added to `vcf_Dmel/`.

## `1_Reads/`

* `1_job_parallel_prefetch.sh`, `2_job_parallel_fasterq.sh`: downlaod the raw reads of *C. grandiflora* and *C. orientalis* from NCBI using SRA codes in `SRA_List.txt` with one job launched to download each `.fastq` file. 

* `3_job_parallel_zip.sh`: compresses the `.fastq` files.

* `4_job_parallel_merge_double_runs.sh`: merges `.fastq` files from same individuals (corresponding to two runs of sequencing for some individuals).

## `2_Trimming/`

* `1_job_parallel_trimming.sh`: trims out Illumina adapters from reads.

## `3_Mapping/`

* `1_job_parallel_mapping.sh`: generates `*.fastq.gz.bam` files from `*_trimmed_1.fastq.gz` and `*_trimmed_2.fastq.gz` using bwa, sorts and indexes `*.fastq.gz.bam` files and generates `*.fastq.gz.sorted.bam` files.

* `2_job_parallel_mark_duplicates.sh`: marks duplicates and adds read groups using Picard tools and generates `*.fastq.gz.sorted_duplMarked_readgroup.bam` files.

## `4_Variant_Calling/`

### `1_Haplotype_Caller/`

* `1_job_parallel_Haplotype_Caller.sh`: calls haplotypes using GATK and generate one `*.g.vcf.gz` file for each `*.fastq.gz.sorted_duplMarked_readgroup.bam` file.

### `2_GenomicsDBImport/`

* `1_job_parallel_GenomicsDBImport.sh`: indexes genome reference `Cr145.fasta` and generate `.bed` files defining scaffolds corresponding to chromosomes (first 8 largest scaffolds) and smaller scaffolds, copies `*.g.vcf.gz` files and their index file `*.g.vcf.gz.tbi` to `2_GenomicsDBImport/` and generates a genomics database for each chromosome based on haplotype calls with GATK.

### `3_GenotypeGVCFs/`

* `1_job_parallel_GenotypeGVCFs.sh`: copies `*.g.vcf.gz` files and their index file `*.g.vcf.gz.tbi` to `3_GenotypeGVCFs/` and calls genotypes from genomics database with GATK and generates one `cr145_i.vcf.gz` file for each chromosome *i*.

### `4_Variant_Filtration/`

* `1_job_parallel_select_SNPs.sh`: keeps only SNP calls (filter out INDELs) in `cr145_i.vcf` files and generates `cr145_i_snps_raw.vcf` file for each chromosome *i*.

* `2_combine_scaffolds.sh`: merges SNP calls from all chromosome into one `cr145_allScaffolds_snps_raw.vcf` file.

* `3_ExtractVariantQualityScores.sh`: converts `cr145_allScaffolds_snps_raw.vcf` into `cr145_allScaffolds_snps_raw.table` exctracting the relevant information for variant filtration.

* `4_Plot_Variant_Scores.sh`: plots the different variant scores with the values applied for variant filtration.

* `5_Variant_Filtration.sh`: filters out low quality variant with GATK and generate `cr145_allScaffolds_snps_filter_1PASSED.vcf`.

* `6_split_species.sh`: splits `cr145_allScaffolds_snps_filter_1PASSED.vcf` between *C. grandiflora* and *C. orientalis* genotypes and generates `cr145_Cg_allScaffolds_snps_filter_1PASSED.vcf` and `cr145_Co_allScaffolds_snps_filter_1PASSED.vcf`.

* `7_Variant_Filtration_DP.sh`: filters out monomorphic sites, sites with more than 2 alleles, sites with too many missing data and genotypes with extreme read depth (different threshold between *C. grandiflora* and *C. orientalis*) and generates `cr145_Co_allScaffolds_snps_filter_1PASSED_DP_filter.vcf.recode.vcf` and `cr145_Cg_allScaffolds_snps_filter_1PASSED_DP_filter.vcf.recode.vcf`.

* `8_vcf_to_table.sh`: converts `cr145_Co_allScaffolds_snps_filter_1PASSED_DP_filter.vcf.recode.vcf` and `cr145_Cg_allScaffolds_snps_filter_1PASSED_DP_filter.vcf.recode.vcf` into `cr145_Co_SNPs.table` and `cr145_Cg_SNPs.table`, respectively.

## `5_Building_Sift_DB/`

* `1_download_SIFT.sh`: downloads SIFT4G from GitHub repository https://github.com/rvaser/sift4g.git.

* `2_Import_Directories_Crubella.sh`, `2_Import_Directories_Dmelanogaster.sh`: download pipeline to build a SIFT database from https://github.com/pauline-ng/SIFT4G_Create_Genomic_DB.git and move all necessary files to the corresponding folders.

In D.5.57 3 very large genes caused SIFT to crash and were excluded from the analysis: genes 53196 and 268838 on chromosome 2L, gene 86906 on chromosome 3L.

* `3_Run_SIFT_Crubella.sh`, `3_Run_SIFT_Dmelanogaster.sh`: convert gene annotation file `.gff` to `.gtf`, build a SIFT database with SIFT4G and generate one `SCF_i.gz` file for each chromosome *i*.

* `4_extract_SIFT_scores_Crubella.sh`, `4_extract_SIFT_scores_Dmelanogaster.sh`: extract SIFT score from `SCF_i.gz` files and generate one `Sift_Dmel_i.txt` and `Sift_Cr145_i.txt` for each chromosome *i*.

## `6_Genetic_Structure/`

### `Capsella_grandiflora/`

* `1_plink.sh`: flags non-independent variants.

* `2_plink.sh`: filters out non-independent variants and exports PCA stats.

* `3_plink.sh`: exports PCA stats when removing first outlier genotypes (in `outliers.txt`).

* `4_plink.sh`: exports PCA stats when removing additional outlier genotypes (in `outliers2.txt`).

* `5_pca.r`: plots 2 first axes of PCA with and without the first outlier genotypes. 

### `Capsella_orientalis/`

* `1_plink.sh`: flags non-independent variants.

* `2_plink.sh`: filters out non-independent variants and exports PCA stats.

* `3_plink.sh`: exports PCA stats when removing outlier genotypes (in `outliers.txt`).

* `4_pca.r`: plots 2 first axes of PCA with and without the outlier genotypes. 

## `7_LD_Analysis/`

### `Capsella_grandiflora/`

* `1_LD_analysis.sh`: splits SNP data into the different chromosomes.

* `2_LD_analysis.r`: generates files `Cg_i_Sift.txt` (containing SNP data for each chromosome *i*, for sites present in the SIFT database), and `Sift_Cg_i.txt` (SIFT database restricted to polymorphic sites).

* `3_LD_analysis.sh`: separates each genotype column into 2 columns for each allele and generates files `Cg_i_Sift` for each chromosome *i*.

* `4_LD_analysis.r`: generates files `Cg_i_Sift_2.txt` for each chromosome *i*, with renames columns and an added column for the outgroup sequence of *Neslia paniculata*.

* `5_LD_analysis_1.r`: separates SNP data from chromosome *i* in files `Cgi_neutr.txt`, `Cgi_m_del.txt` and `Cgi_del.txt`, for sites at which *neutr* (Sift score = 1), *m_del* (Sift score between 0.05 and 1) and *del* (Sift score <= 0.05) are segregating and at which the variant of *N. paniculata* is known. Also generates `Cgi _NA.txt` files with missing data.

* `6_LD_analysis_1.r`: generates files `Cgi_mut_freq_2.txt` and `Cgi_mut_genotype.txt` (where mut=neutr, m_del or del) holding frequencies of derived variants on chromosome i (`freq_2.txt`) and list of individuals heterozygous or homozygous for derived variants (`genotype.txt`)

* `7_list_genes.sh`: generates file `Cr145_genes.txt` with the list of genes from annotation `Cr145.gtf.gz`.

* `8_list_single_genes.r`: generates files `Cgi_genes.txt` for each chromosome *i* with the list of genes on that chromosome with beginning and end positions.

* `9_LD_analysis_1.r`: generates files `Cgi_mut_freq_gene.txt` holding frequencies of derived variants on chromosome *i*, with columns indicating the gene in which the SNP is located, and beginning/end positions of gene.

* `10_LD_analysis_1.r`: generates files `Cgi_genotype.txt` and `Cgi_freq_2.txt` combining all mutation types (used for heterozygosity block analysis).

* `11_LD_analysis_1.r`, `11_LD_analysis_1_del_neutr.r`, `11_LD_analysis_1_neutr.r`: generate files `Cgi_mut_Delta_AB.txt` with LD (and other moments) between all pairs of neutr, m_del and del mutations within a distance of 1.5kb and excluding outiler genotypes from LD computation.

* `12_LD_analysis_del.r`, `12_LD_analysis_m_del.r`, `12_LD_analysis_neutr.r`: generate files `Cg_mut_Delta_AB_mean.txt` with the average LD (and other moments) between pairs of mutations of the same class of distance and the 95% confidence interval computed by bootstrapping. 

* `12_LD_analysis_del_between.r`, `12_LD_analysis_del_within.r`, `12_LD_analysis_m_del_between.r`, `12_LD_analysis_m_del_within.r`: same as above but computing LD (and other moments) only between pairs of mutations within a gene or between genes.

* `12_LD_analysis_del_AT.r`, `12_LD_analysis_del_CG.r`, `12_LD_analysis_m_del_AT.r`, `12_LD_analysis_m_del_CG.r`: same as above but computing LD (and other moments) only between pairs of mutations with an AT base or CG base.

#### `polarizing_by_SIFT_score_only/`

Same analysis as in `Capsella_grandiflora/`, but keeping all *del* and *m_del* variants (even if no info on ancestral/derived status) and polarizing only by the SIFT status (*neutr* variants as the ancestral status and *del* and *m_del* variants as the derived status). In `4_LD_analysis.r` and `5_LD_analysis_1.r` the outgroup sequence of *N. paniculata* is not included and is not used to polarize mutations.

#### `frequency_filters/`

Same analysis as in `Capsella_grandiflora/`, but applying different filters based on allele frequency before measuring LD between neutral derived variants: `12_LD_analysis_neutr_freq.r` computes LD within different frequency bins, `12_LD_analysis_neutr_maf.r` within different minor allele frequency (MAF) bins and `12_LD_analysis_neutr_nb.r` within the same count of derived allele.

### `Capsella_orientalis/`

Same analysis as in `Capsella_grandiflora/` exept that SNP calls from `C. orientalis` are used and that in `11_LD_analysis_no_het.r`, `12_LD_analysis_1_no_het.r` and `13_LD_analysis_mut_no_het.r` heterozygous variants are filtered out.

### `Drosophila_melanogaster/`

* `1_vcf_to_table.sh`: writes data in `.table` format.

* `2_split_per_chrom.sh`: splits SNP data per chromosome, reformats files with SIFT scores.

* `3_Sift_Dmel.r`: writes data per chromosome in `Dmel_chrom.txt` files (where *chrom*=2L, 2R...) and rewrites SIFT scores in S`ift_Dmel_chrom.txt` files.

* `4_Dmel_Sift.r`: generates files `Dmel_chrom_Sift.txt` with SNP data at sites for which we have a Sift Score.

* `5_LD_analysis_chrom.r`: separates SNP data in files `Dmel_chrom_neutr.txt`, `Dmel_chrom_m_del.txt` and `Dmel_chrom_del.txt`, for sites at which *neutr* (Sift score = 1), *m_del* (Sift score between 0.05 and 1) and *del* (Sift score <= 0.05) are segregating. Also generates `Dmel_chrom_NA.txt` files with missing data.

* `6_LD_analysis_chrom.r`: generates files `Dmel_chrom_mut_freq.txt` and `Dmel_chrom_mut_genotype.txt` (where *mut*=*neutr*, *m_del* or *del*) holding frequencies of deleterious alleles and individuals carrying deleterious alleles (for *m_del*, *del* sites) or frequencies / individuals carrying a random allele for neutral sites.

* `7_freq_genes_chrom.r`: generates files `Dmel_chrom_mut_freq_gene.txt` (where *mut*=*neutr*, *m_del* or *del*) holding frequencies of deleterious alleles and individuals carrying deleterious alleles (for *m_del*, *del* sites) or frequencies / individuals carrying a random allele for neutral sites along with columns indicating the gene in which the SNP is located, and beginning/end positions of gene.

* `8_LD_analysis_chrom.r`: generates files `Dmel_chrom_mut_Delta_AB.txt` with LD (and other moments) between all pairs of *neutr*, *m_del* and *del* mutations, and file `Dmel_chrom_del_neutr_Delta_AB.txt` with LD and other moments between neutral and deleterious alleles.

* `9_LD_analysis_mut.r`: generates files `Dmel_mut_Delta_AB_mean.txt` holding averages and confidence intervals (obtained by bootstrapping) of LD and other moments between mutations of type mut, over each distance class.

#### `with_outgroup/`

Analysis where SNPs are oriented by ancestry (keeping only derived m_del and del mutations).

* `1_RepMask_chrom.sh`: masks repeats (using RepeatMasker) in `dmel-chrom-chromosome-r5.57.fasta` for genome alignment with *D. yakuba* and generates files .

* `2_align_Dmel_chrom_Dyak.sh`: aligns chrom with *D. yakuba* genome sequence, using lastz and python scripts provided by Tianlin Duan. Generates files `Dmel_chrom_Dyak_NPSeq_masked_dan_sorted_complement.tab`.

* `3_LD_analysis_1_chrom.r`: generates files `Dmel_chrom_neutr.txt`, `Dmel_chrom_m_del.txt` and `Dmel_chrom_del.txt`, including the ancestral nucleotide (from *D. yakuba* sequence).

* `4_LD_analysis_2_chrom.r`: generates files `Dmel_chrom_mut_freq.txt` and `Dmel_chrom_mut_genotype.txt`, holding frequencies of derived variants (of type mut) and individuals carrying these variants (LD can then be computed using `8_LD_analysis_chrom.r` and `9_LD_analysis_chrom.r` in `/Drosophila_melanogaster/`, see above)

* `5_LD_analysis_4_neutr_freq.r`, `LD_analysis_4_neutr_maf.r`: to compute LD between neutral alleles at similar frequencies.

## `8_SV_Analysis/`

Analysis of blocks of heterozygosity in *C. grandiflora* and their contribution to LD between derived  deleterious mutations and comparison with structural variants detected with Smoove and Delly.

### `1_Block_detection/`

* `1_blocki.r`: generates files `Cgi_blocks.txt`, containing blocks of heterozygosity on chromosome *i* (containing at least two sites at which one allele is present only in heterozygous state, in the same individuals, distant by less than 2kb).

* `2_block_listi.r`: generates files `Cgi_blocks_stats.txt` containing list of blocks with at least 5 del mutations on chromosome i.

* `3_block_list_indi.r`: generates `Cgi_blocks_stats_ind.txt` with list of heterozygous individuals for each block.

* `4_cover_parallel_i.sh`: launches `launchVCF.sh` and obtains coverage info from vcf, for each individual and over each block.

* `5_coverind.sh`: generates `coverind.idepth` file containing mean coverage per individual.

* `6_block_cover_stats_nbi.r`: generates files `Cgi_blocks_stats_cover_nb.txt` containing for each block, the mean coverage over individuals containing heterozygosity block and the mean coverage over individuals not containing heterozygosity block, and coverages scaled by mean coverage of individual. Column all_het contains 1 if all individuals carry the heterozygosity block.  

### `2_LD_block_no_block/`

* `1_LD_without_bloci.r`: generates files `Cgi_del_Delta_AB_without_block_factx_nbhetj.txt`, containg pairwise LD measures after removing SNP present in heterozygosity blocks present in at least *j* individuals, for which the scaled coverage (over the block) of individuals carrying the heterozygosity block is at least *x* times higher than in individuals not carrying the block.

* `2_LD_analysis_mut_without_block.r`: generates means and confidence intervals for each distance class from files `Cgi_del_Delta_AB_without_block_factx_nbhetj.txt`.

### `3_SV_calling_Delly/`

* `1_job_parallel_delly_Cg.sh`: launches `launch_delly_Cg.sh` and runs Delly on each individual, generating a `file ID.table` holding delly output for individual with ID code *ID*.

### `4_SV_calling_Smoove/`

* `1_job_parallel_smoove_Cg.sh`: launches `launch_smoove_Cg.sh` and runs Delly on each individual, generating a folder `/ID_results/` containing a `file ID.table` holding delly output for individual with ID code *ID*.

### `5_SV_Analysis/`

* `1_match_SV.sh`: launches `launch_match_SV.sh` and `script_match_SV.r` generating files `Cg_i_SV_PASS_block_j_delly.txt` and `Cg_i_SV_PASS_block_j_smoove.txt` for each chromosome *i* holding the information of the overlap rate between each block *j* (present in file `Cgi_block_fact1.3_nbhet1.txt`) and the SV it overlaps, the ratio of the length of the overlapping block and SV, whether the SV is at the heterozygous or homozygous state, the quality of the SV detected and whether it passed the quality filter.

* `2_match_SV_filter_delly.sh`, `2_match_SV_filter_smoove.sh`: launch `script_match_SV_filter_delly.r` and `script_match_SV_filter_smoove.r` generating files `Cgi_SV_PASS_block_j_smoove_filter.txt` for each block *j* in chromosome *i* holding a list of the blocks for which the overlap ratio is comprised between 0.05 and 1 and files `Cgi_SV_PASS_block_j_delly_list_IND.txt` and `Cgi_SV_PASS_block_j_smoove_list_IND.txt` holding a list of individuals carrying the heterozygosity block and files `Cgi_SV_PASS_no_block_j_delly_list_IND.txt` and `Cgi_SV_PASS_no_block_j_smoove_list_IND.txt` holding a list of 5 individuals not carrying the block. 

* `3_launch_samplot_Delly.sh`, `3_launch_samplot_Smoove.sh`: generates plots `i_no_block_j_start_end_ind.png` showing the SVs detected by Smoove and Delly along with the coverage in the region of the heterozygosity block *j* (between position *start* and *end* in scaffold *i*) for each individual *ind* present in files `Cgi_SV_PASS_block_j_delly_list_IND.txt`, `Cgi_SV_PASS_block_j_smoove_list_IND.txt`, `Cgi_SV_PASS_no_block_j_delly_list_IND.txt` and `Cgi_SV_PASS_no_block_j_smoove_list_IND.txt`.



### References:

<ul>
<li><div class="csl-entry">Ågren, J. A., Wang, W., Koenig, D., Neuffer, B., Weigel, D., &#38; Wright, S. I. (2014). Mating system shifts and transposable element evolution in the plant genus Capsella. <i>BMC Genomics</i>, <i>15</i>(1), 602. https://doi.org/10.1186/1471-2164-15-602</div></li>
<li><div class="csl-entry">Huang, H. R., Liu, J. J., Xu, Y., Lascoux, M., Ge, X. J., &#38; Wright, S. I. (2018). Homeologue-specific expression divergence in the recently formed tetraploid Capsella bursa-pastoris (Brassicaceae). <i>New Phytologist</i>, <i>220</i>(2), 624–635. https://doi.org/10.1111/nph.15299</div></li>
<li><div class="csl-entry">Josephs, E. B., Lee, Y. W., Stinchcombe, J. R., &#38; Wright, S. I. (2015). Association mapping reveals the role of purifying selection in the maintenance of genomic variation in gene expression. <i>Proceedings of the National Academy of Sciences of the United States of America</i>, <i>112</i>(50), 15390–15395. https://doi.org/10.1073/pnas.1503027112</div></li>
<li><div class="csl-entry">Kryvokhyzha, D., Milesi, P., Duan, T., Orsucci, M., Wright, S. I., Glémin, S., &#38; Lascoux, M. (2019). Towards the new normal: transcriptomic convergence and genomic legacy of the two subgenomes of an allopolyploid weed (Capsella bursa-pastoris). <i>PLoS Genetics</i>, <i>15</i>(5), e1008131. https://doi.org/10.1371/journal.pgen.1008131</div></li>
<li><div class="csl-entry">Sandler, G., Wright, S. I., &#38; Agrawal, A. F. (2021). Patterns and causes of signed linkage disequilibria in flies and plants. <i>Molecular Biology and Evolution</i>, <i>38</i>(10), 4310–4321. https://doi.org/10.1093/molbev/msab169</div></li> 
</ul>
