#!/usr/bin/bash

#SBATCH --job-name=msprime_LD_launch    # Job name

#SBATCH --array=1-5000%25

#SBATCH --export=ALL

#SBATCH --ntasks=1                   # Run on a single CPU

#SBATCH --mem=1gb                     # Job memory request

#SBATCH --time=2:00:00               # Time limit hrs:min:sec

#SBATCH --output=array_%A-%a.out  # Standard output for a job array


base=$(( (SLURM_ARRAY_TASK_ID - 1) * 2 + 1 ))

run_msprime () {

    lineparam=$( sed "${1}q;d" param )

    N=$(echo $lineparam | awk '{print $1}')
    mu=$(echo $lineparam | awk '{print $2}')
    r=$(echo $lineparam | awk '{print $3}')
    ploidy=$(echo $lineparam | awk '{print $4}')
    length=$(echo $lineparam | awk '{print $5}')
    samples=$(echo $lineparam | awk '{print $6}')
    batch=$(echo $lineparam | awk '{print $7}')
    rep=$(echo $lineparam | awk '{print $8}')

    python3 run_msprime.py --N ${N} --mu ${mu} --r ${r} --ploidy ${ploidy} --length ${length} --samples ${samples} --batch ${batch} --rep ${rep}

}

run_msprime $base &
run_msprime $((base+1)) &

wait
