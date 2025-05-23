#! /bin/bash
#SBATCH --partition long
#SBATCH --cpus-per-task 5
#SBATCH --mem 50GB

TMPDIR=".../tmp"
mkdir -p "${TMPDIR}"
TMP="${TMPDIR}"
TEMP="${TMPDIR}"
export TMPDIR TMP TEMP

git clone https://github.com/pauline-ng/SIFT4G_Create_Genomic_DB.git scripts_to_build_SIFT_db

mv .../5_Building_Sift_DB/3_Run_SIFT_Dmelanogaster.sh .../5_Building_Sift_DB/scripts_to_build_SIFT_db/

mv .../Reference_genome/dmel-all-filtered-r5.57.gff .../5_Building_Sift_DB/scripts_to_build_SIFT_db/

mv .../Reference_genome/dmel-all-aligned-r5.57.fa .../5_Building_Sift_DB/scripts_to_build_SIFT_db/

mv Dmelanogaster.config .../5_Building_Sift_DB/scripts_to_build_SIFT_db/

mv .../Protein_DB/uniref90.fasta .../5_Building_Sift_DB/scripts_to_build_SIFT_db/protein_DB/
