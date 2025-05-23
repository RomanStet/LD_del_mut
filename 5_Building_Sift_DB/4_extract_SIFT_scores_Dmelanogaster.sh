#! /bin/bash
#SBATCH --partition fast
#SBATCH --cpus-per-task 5
#SBATCH --mem 15GB

OUTFOLDER=".../Sift_annotation"
SIFT_FOLDER=".../5_Building_Sift_DB/scripts_to_build_SIFT_db/Dmel/"
SIFT_EXPORT=".../Sift_annotation/"

for i in "2L 2R 3L 3R X"
do
	gunzip ${SIFT_FOLDER}SCF_${i}.gz

	head -1 ${SIFT_FOLDER}SCF_${i} > ${OUTFOLDER}Sift${i}
	grep CDS ${SIFT_FOLDER}SCF_${i} >> ${OUTFOLDER}Sift${i}

	cut -f1-3,11-13 ${OUTFOLDER}Sift${i} > ${OUTFOLDER}temp
	mv ${OUTFOLDER}temp ${SIFT_EXPORT}Sift_Dmel_${i}.txt
done



