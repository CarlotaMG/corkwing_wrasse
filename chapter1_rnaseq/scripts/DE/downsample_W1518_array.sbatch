#!/bin/bash
#SBATCH --job-name=ds_W1518
#SBATCH --account=nn12014k
#SBATCH --array=0-100
#SBATCH --time=03:00:00
#SBATCH --mem-per-cpu=12G
#SBATCH --cpus-per-task=1
#SBATCH --output=jobs/downsample_W1518/%x_%A_%a.out

# Run from the chapter1_rnaseq folder:
#   mkdir -p jobs/downsample_W1518
#   sbatch scripts/DE/downsample_W1518_array.sbatch
# Task 0 = reference run (all fish); tasks 1-100 = W15 x W18 pair combinations.

set -o errexit
set -o nounset

module --quiet purge
module load R-bundle-Bioconductor/3.22-foss-2025b-R-4.5.2

Rscript scripts/DE/downsample_W1518_array.R
