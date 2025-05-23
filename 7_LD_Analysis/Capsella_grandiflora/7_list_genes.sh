GENOME_FOLDER=".../Reference_genome/"
LD_ANALYSIS_FOLDER=".../7_LD_Analysis/Capsella_grandiflora/"

cd ${GENOME_FOLDER}

zcat Cr145.gtf.gz | awk '$3~/transcript/ {print$0}' > Cr145transcr.txt

sed 's/transcript_id.*gene_id "//g' Cr145transcr.txt > temp.txt

sed 's/"//g' temp.txt > Cr145_genes.txt

rm temp.txt
