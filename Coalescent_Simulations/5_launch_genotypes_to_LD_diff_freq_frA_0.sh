#!/bin/bash
#
#SBATCH -o job9_d.out
#SBATCH -e job9_d.err
#SBATCH --cpus-per-task 1
#SBATCH --mem 2GB

Rscript genotypes_to_LD_diff_freq_frA_0.R
