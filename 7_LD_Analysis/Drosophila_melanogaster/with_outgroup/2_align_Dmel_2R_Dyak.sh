#! /bin/bash
#SBATCH -o job_align_2R.out
#SBATCH -e job_align_2R.err
#SBATCH --partition long
#SBATCH --cpus-per-task 5
#SBATCH --mem 50GB

FOLDER=".../7_LD_Analysis/Drosophila_melanogaster/with_outgroup/"

module load lastz/1.04.22
module load ucsc-fatotwobit/377
module load ucsc-fasize/377
module load ucsc-axtchain/455
module load ucsc-chainprenet/377
module load ucsc-chainnet/455
module load ucsc-netsyntenic/377
module load ucsc-nettoaxt/377
module load ucsc-axtsort/377
module load ucsc-axttomaf/377
module load python/3.9

lastz ${FOLDER}RepMask_2L/dmel-2L-chromosome-r5.57.fasta.masked ${FOLDER}RepMask_dyak/dyak-all-chromosome-r1.3.fasta.masked ‑‑recoverseeds --gapped --nochain --gfextend --strand=both --format=axt --output=Dmel_2L_Dyak_masked_dan.axt --inner=2000 --gappedthresh=6000 --hspthresh=2500

faToTwoBit RepMask_2L/dmel-2L-chromosome-r5.57.fasta.masked 2bit/dmel_2L_masked_major.2bit
faSize RepMask_2R/dmel-2L-chromosome-r5.57.fasta.masked -detailed > sizes/dmel_2L_masked_major.sizes

axtChain -minScore=1000 -linearGap=medium Dmel_2L_Dyak_masked_dan.axt 2bit/dmel_2L_masked_major.2bit 2bit/dyak_masked.2bit Dmel_2L_Dyak_masked_dan.chain

chainPreNet Dmel_2L_Dyak_masked_dan.chain sizes/dmel_2L_masked_major.sizes sizes/dyak_masked.sizes Dmel_2L_Dyak_masked_dan.net.chain
chainNet Dmel_2L_Dyak_masked_dan.net.chain -verbose=1 sizes/dmel_2L_masked_major.sizes sizes/dyak_masked.sizes stdout /dev/null | netSyntenic stdin Dmel_2L_Dyak_masked_dan.synt.net

netToAxt Dmel_2L_Dyak_masked_dan.synt.net Dmel_2L_Dyak_masked_dan.net.chain 2bit/dmel_2L_masked_major.2bit 2bit/dyak_masked.2bit stdout | axtSort stdin Dmel_2L_Dyak_masked_dan.synt.axt
axtToMaf Dmel_2L_Dyak_masked_dan.synt.axt sizes/dmel_2L_masked_major.sizes sizes/dyak_masked.sizes Dmel_2L_Dyak_masked_dan.synt.maf

python MAF-TAB_reference.py -i Dmel_2L_Dyak_masked_dan.synt.maf -o Dmel_2L_Dyak_masked_dan.tab
head -n 1 Dmel_2L_Dyak_masked_dan.tab > Dmel_2L_Dyak_masked_dan_sorted.tab
tail -n +2 Dmel_2L_Dyak_masked_dan.tab | sort -k 1V -k 2n >> Dmel_2L_Dyak_masked_dan_sorted.tab
cut -f 1,2,4 Dmel_2L_Dyak_masked_dan_sorted.tab > Dmel_2L_Dyak_NPSeq_masked_dan_sorted.tab
python reverseNegativeStrand.py -i Dmel_2L_Dyak_masked_dan_sorted.tab -o Dmel_2L_Dyak_NPSeq_masked_dan_sorted_complement.tab

