#!/bin/bash

module load r/4.1.0

srun Rscript .../8_SV_Analysis/5_SV_Analysis/script_match_SV.r $1 $2 $3 $4 $5






