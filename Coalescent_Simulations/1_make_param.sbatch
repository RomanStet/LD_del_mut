#! /usr/bin/bash
#SBATCH --job-name=msprime_LD    # Job name

#SBATCH --ntasks=1                   # Run on a single CPU

#SBATCH --mem=1GB                     # Job memory request

#SBATCH --time=01:00:00               # Time limit hrs:min:sec

#SBATCH --output=serial_test_%j.log   # Standard output and error log

batch=20
rep=500
N="25000"
r="0.0004"
mu="0.01"
ploidy="2"
length="1"
samples="200"

for k in ${mu}
do
    for j in ${r}
    do
        for l in $(seq 1 1 ${batch})
        do
            for i in $(seq 1 1 ${rep})
            do
                echo "${N} ${k} ${j} ${ploidy} ${length} ${samples} ${l} ${i}" >> param
            done
        done
    done
done



