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
thaw_data_dir <- "output_data"

# Model output of the mineralisation runs (large: monthly, depth-resolved NetCDF files).
# Set to a folder with enough space, e.g. on a separate storage server.
model_output_dir <- "/storage/capacity/occr_geco/data_2/scratch/loxley"

main_runs_dir <- file.path(model_output_dir, "mineralisation_output_data_final_corr")   # 4D_min_models.R
ext_runs_dir  <- file.path(model_output_dir, "mineralisation_output_data_ext_corr")     # 4D_min_extended.R (including spin-out)
fixT_runs_dir <- file.path(model_output_dir, "mineralisation_output_data_fixT_corr")    # 4D_min_fixT.R


# ------------------------------------------------------------
# Figures: graphs/
#   main_text/          figures of the main text
#   supplementary/      figures of the Supporting Information
#   additional_graphs/  all other figures (checks, alternative versions),
#                       one subfolder per script: additional_graphs/<script name>/
# ------------------------------------------------------------
graphs_dir     <- "graphs"
fig_main_dir   <- file.path(graphs_dir, "main_text")
fig_supp_dir   <- file.path(graphs_dir, "supplementary")
fig_extra_root <- file.path(graphs_dir, "additional_graphs")

# ------------------------------------------------------------
# Tables: analysis/<script name>/
#   csv tables (and small caches) written by the analysis scripts,
#   one folder per script, named like the script
# ------------------------------------------------------------
analysis_dir <- "analysis"

invisible(lapply(c(fig_main_dir, fig_supp_dir, fig_extra_root, analysis_dir),
                 dir.create, recursive = TRUE, showWarnings = FALSE))

# Folder for the tables of one script, e.g. analysis_folder("flux_comparison")
#   -> "analysis/flux_comparison" (created if needed)
analysis_folder <- function(script) {
  d <- file.path(analysis_dir, script)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

# Folder for the additional figures of one script, e.g. extra_fig_folder("flux_comparison")
#   -> "graphs/additional_graphs/flux_comparison" (created if needed)
extra_fig_folder <- function(script) {
  d <- file.path(fig_extra_root, script)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}
