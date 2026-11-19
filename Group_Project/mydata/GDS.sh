#!/bin/bash
#SBATCH --job-name=GDS
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --output=./logs/%x.%A_%a.out
#SBATCH --error=./logs/%x.%A_%a.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=cbell7@uvm.edu
#SBATCH --time=30:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G

module load Rtidyverse

Rscript --vanilla  createGDS.R

echo "Job complete"
