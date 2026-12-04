#!/bin/bash
# Maps of N_inorg. Submit from the project root:  sbatch slurm/maps.sh
#SBATCH --job-name=Ninorg_maps
#SBATCH --chdir=/storage/homefs/lo21q255/coding_first_chapter
#SBATCH --output=logs/Ninorg_maps.out
#SBATCH --error=logs/Ninorg_maps.err
#SBATCH --nodes=1
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=Ninorg_maps_%j.out
#SBATCH --partition=cpu-invest
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker

module load R/4.4.2-gfbf-2024a
module load GDAL/3.10.0-foss-2024a

module load R          # adjust to the R module of your cluster

Rscript R_scripts/N_inorg_maps.R