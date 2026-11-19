#!/usr/bin/env bash
#SBATCH -c 1
#SBATCH -N 1 # on one node
#SBATCH -t 30:00:00 # Adjust as needed
#SBATCH --mem 200G # Adjust as needed
#SBATCH -p general
#SBATCH -o gradientforest.%a.out # Standard output
#SBATCH --array=1-10 # Run 10 jobs
#SBATCH --mail-type=ALL
#SBATCH --mail-user=daniel.sadler@uvm.edu

module load Rtidyverse/4.4.1

### Run R script with task ID
Rscript --vanilla GFarray2.R $SLURM_ARRAY_TASK_ID

my_job_header
date
echo "done"