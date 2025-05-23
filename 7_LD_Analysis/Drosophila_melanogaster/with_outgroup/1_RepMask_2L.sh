#! /bin/bash
#SBATCH -o Rep_2L.out
#SBATCH -e Rep_2L.err
#SBATCH --partition long
#SBATCH --cpus-per-task 16
#SBATCH --mem 50GB

GENOME=".../Reference_genome/"


#### #######
module load repeatmasker

RepeatMasker -pa 16 -a -e ncbi -dir RepMask_2L -noint -xsmall ${GENOME}dmel-2L-chromosome-r5.57.fasta
