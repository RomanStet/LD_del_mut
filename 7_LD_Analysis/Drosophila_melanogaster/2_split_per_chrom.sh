#! /bin/bash
#SBATCH --partition fast
#SBATCH --cpus-per-task 2
#SBATCH --mem 1GB

FOLDER_LD_ANALYSIS=".../7_LD_Analysis/Drosophila_melanogaster/"
FOLDER_SIFT=".../Sift_annotation/"

cd ${FOLDER_LD_ANALYSIS}

cut -f1 ZI_allchrom_clean_bi_samples.table > col1
cut -f2 ZI_allchrom_clean_bi_samples.table > col2
paste -d"_" col1 col2 > pos
paste pos ZI_allchrom_clean_bi_samples.table > temp
mv temp SNP_Dmel
rm col1 col2 pos

head -1 SNP_Dmel > Dmel_2L
grep 2L_ SNP_Dmel >> Dmel_2L

head -1 SNP_Dmel > Dmel_2R
grep 2R_ SNP_Dmel >> Dmel_2R

head -1 SNP_Dmel > Dmel_3L
grep 3L_ SNP_Dmel >> Dmel_3L

head -1 SNP_Dmel > Dmel_3R
grep 3R_ SNP_Dmel >> Dmel_3R

head -1 SNP_Dmel > Dmel_X
grep X_ SNP_Dmel >> Dmel_X


cd ${FOLDER_SIFT}

mv Sift_Dmel_2R.txt Sift2R
sed -i -e '1s/#Position/POS/' Sift2R

mv Sift_Dmel_3R.txt Sift3R
sed -i -e '1s/#Position/POS/' Sift3R

mv Sift_Dmel_2L.txt Sift2L
sed -i -e '1s/#Position/POS/' Sift2L

mv Sift_Dmel_3L.txt Sift3L
sed -i -e '1s/#Position/POS/' Sift3L

mv Sift_Dmel_X.txt SiftX
sed -i -e '1s/#Position/POS/' SiftX


