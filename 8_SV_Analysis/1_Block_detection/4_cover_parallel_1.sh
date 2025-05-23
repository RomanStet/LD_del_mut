#! /bin/bash

tail -n+2 Cg1_block_stats.txt | while read line
do
	FIRST=$(echo $line | awk '{print $3}')
	LAST=$(echo $line | awk '{print $4}')

	CHROM=$(echo $line | awk '{print $1}')
	SCAFF="SCF_$CHROM"

	BLOCK=$(echo $line | awk '{print $2}')
	NAME="block${CHROM}_${BLOCK}"

	sbatch -p fast launchVCF.sh $NAME $SCAFF $FIRST $LAST 
done
