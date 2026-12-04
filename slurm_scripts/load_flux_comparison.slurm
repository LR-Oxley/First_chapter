#!/bin/bash
#SBATCH --job-name=flux_comparison_load
#SBATCH --chdir=/storage/homefs/lo21q255/coding_first_chapter
#SBATCH --output=logs/N_budget_load_%j.out
#SBATCH --error=logs/N_budget_load_%j.err
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --partition=cpu-invest
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker

module load R/4.4.2-gfbf-2024a
module load GDAL/3.10.0-foss-2024a

Rscript R_scripts/flux_comparison.R load