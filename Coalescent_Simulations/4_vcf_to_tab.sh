#! /usr/bin/bash
#SBATCH --job-name=vcf_to_tab    # Job name

#SBATCH --array=1-5000%30

#SBATCH --export=ALL

#SBATCH --ntasks=1                   # Run on a single CPU

#SBATCH --mem=1GB                     # Job memory request

#SBATCH --time=2:00:00               # Time limit hrs:min:sec

#SBATCH --output=array_%A-%a.out  # Standard output for a job array

batch=20
rep=500
N="25000"
r="0.0004"
mu="0.01"
samples="200"

base=$(( (SLURM_ARRAY_TASK_ID - 1) * 2 + 1 ))

run_bcftools () {
        lineparam=$( sed "${1}q;d" param )

        N=$(echo $lineparam | awk '{print $1}')
    	mu=$(echo $lineparam | awk '{print $2}')
    	r=$(echo $lineparam | awk '{print $3}')
    	samples=$(echo $lineparam | awk '{print $6}')
    	batch=$(echo $lineparam | awk '{print $7}')
    	rep=$(echo $lineparam | awk '{print $8}')

        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' N_${N}_mu_${mu}_r_${r}_samples_${samples}_batch_${batch}_rep_${rep}.vcf | tr '|' '\t' > N_${N}_mu_${mu}_r_${r}_samples_${samples}_batch_${batch}_rep_${rep}.tsv

}

run_bcftools $base &
run_bcftools $((base+1)) &

wait
