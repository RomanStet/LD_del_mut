#!/bin/bash

BLOCK_FOLDER=".../8_SV_Analysis/1_Block_detection/"
SV_ANALYSIS_FOLDER=".../8_SV_Analysis/5_SV_Analysis/"

species="Cg"

for i in $(seq 1 8)
do
	mkdir match_SV_${species}${i}
	cd match_SV_${species}${i}
	cat ${BLOCK_FOLDER}${species}${i}_block_fact1.3_nbhet1.txt > temp_${species}${i}
	sed -i '1d' temp_${species}${i}

	(cat temp_${species}${i}; echo) | while read line
	do
		start=$(echo $line | awk '{print $3}')
		end=$(echo $line | awk '{print $4}')
		num_block=$(echo $line | awk '{print $2}')
		sbatch -p fast ${SV_ANALYSIS_FOLDER}launch_match_SV.sh $species $i $start $end $num_block
	done
	cd ..
done

