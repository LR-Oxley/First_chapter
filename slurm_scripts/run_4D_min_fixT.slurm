#!/bin/bash
#SBATCH --job-name=min4D_fixT
#SBATCH --chdir=/storage/homefs/lo21q255/coding_first_chapter
#SBATCH --output=logs/slurm_%x_%A_%a.out
#SBATCH --error=logs/slurm_%x_%A_%a.err
#SBATCH --time=12:00:00          
#SBATCH --cpus-per-task=2
#SBATCH --array=0-17%4
#SBATCH --mem=85G
#SBATCH --nodes=1
#SBATCH --partition=cpu-invest

# Investment account
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker

module load R/4.4.2-gfbf-2024a
module load GDAL/3.10.0-foss-2024a

# One task per SSP x model combination (18 tasks):
#   SSP1-2.6, SSP2-4.5: Nor, MRI, MIROC6, FGOALS          (4 each)
#   SSP3-7.0, SSP5-8.5: Nor, MRI, MIROC6, FGOALS, E3SM    (5 each)
TASKS=(
  "126 Nor" "126 MRI" "126 MIROC6" "126 FGOALS"
  "245 Nor" "245 MRI" "245 MIROC6" "245 FGOALS"
  "370 Nor" "370 MRI" "370 MIROC6" "370 FGOALS" "370 E3SM"
  "585 Nor" "585 MRI" "585 MIROC6" "585 FGOALS" "585 E3SM"
)


read SSP MODEL <<< "${TASKS[$SLURM_ARRAY_TASK_ID]}"

echo "Running 4D mineralisation for SSP $SSP, model $MODEL (task $SLURM_ARRAY_TASK_ID)"

Rscript R_scripts/4D_min_fixT.R  "$SSP" "$MODEL"

echo "Finished: $(date)"