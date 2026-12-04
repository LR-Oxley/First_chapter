#!/bin/bash
#SBATCH --job-name=minN_ssp126
#SBATCH --chdir=/storage/homefs/lo21q255/coding_first_chapter
#SBATCH --output=logs/slurm_%x_%A_%a.out
#SBATCH --error=logs/slurm_%x_%A_%a.err
#SBATCH --time=16:00:00      
#SBATCH --cpus-per-task=2
#SBATCH --nodes=1
#SBATCH --mem=85G               
#SBATCH --array=0-3
#SBATCH --partition=cpu-invest

# Investment account
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker

module load R/4.4.2-gfbf-2024a
module load GDAL/3.10.0-foss-2024a

# SSP1-2.6 only: one task per model (4 tasks)
SSP=126
MODELS=(Nor MRI MIROC6 FGOALS)
MODEL=${MODELS[$SLURM_ARRAY_TASK_ID]}

echo "Running 4D mineralisation + spin-out for SSP $SSP, model $MODEL (task $SLURM_ARRAY_TASK_ID)"

for f in "output_data_final/ALD_corr_${SSP}_60N_${MODEL}.nc" \
         "output_data_final/arctic_total_thawed_${SSP}_60N_${MODEL}.nc"; do
  if [[ ! -f "$f" ]]; then
    echo "Missing input: $f (run N_thaw_models.R first)"; exit 1
  fi
done


Rscript R_scripts/4D_min_extended.R "$SSP" "$MODEL"