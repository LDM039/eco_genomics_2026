#!/usr/bin/env bash
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 12:00:00
#SBATCH --mem=200G
#SBATCH -p general
#SBATCH -o gradientforest.%a.out
#SBATCH --mail-type=ALL
#SBATCH --array=2-10
#SBATCH --mail-user=ldmathew@uvm.edu

module load Rtidyverse/4.4.1

cd /users/l/d/ldmathew/projects/eco_genomics_2026/Group_Project/mydata

Rscript --vanilla 3.GFchunking.R

date
echo "Chunk $SLURM_ARRAY_TASK_ID done"

