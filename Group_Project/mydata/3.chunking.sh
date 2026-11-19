#!/usr/bin/env bash
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 12:00:00
#SBATCH --mem=200G
#SBATCH -p general
#SBATCH -o gradientforest.%a.out
#SBATCH --mail-type=ALL
#SBATCH --array=1-10
#SBATCH --mail-user=daniel.sadler@uvm.edu

module load Rtidyverse/4.4.1

cd /gpfs1/home/d/s/dsadler1/scratch/SeaUrchinEnvPop/GDS/gradientforest

Rscript --vanilla GFchunking.R

date
echo "Chunk $SLURM_ARRAY_TASK_ID done"

