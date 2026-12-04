# ============================================================
# config.R: folders used by all scripts
#
# Set the paths here once; every script reads them with
#   source("R_scripts/config.R")
# Relative paths are relative to the project folder (the folder the
# scripts are run from).
# ============================================================

# z* and N in the active layer (ALD_corr_*.nc, arctic_total_thawed_*.nc):
# written by ALD_models_plot.R and N_thaw_models.R, a few GB, inside the project
thaw_data_dir <- "output_data_final"

# Model output of the mineralisation runs (large: monthly, depth-resolved NetCDF files).
# Set to a folder with enough space, e.g. on a separate storage server.
model_output_dir <- "/storage/capacity/occr_geco/data_2/scratch/loxley"

main_runs_dir <- file.path(model_output_dir, "mineralisation_output_data_final_corr")        # 4D_min_models.R
ext_runs_dir  <- file.path(model_output_dir, "mineralisation_output_data_ext_corr")    # 4D_min_extended.R (including spin-out)
fixT_runs_dir <- file.path(model_output_dir, "mineralisation_output_data_fixT_corr")   # 4D_min_fixT.R