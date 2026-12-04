# ==============================================================================
# N_thaw_models.R
#
# N in the active layer of the pan-Arctic (60-90 N), 1850-2099,
# for one CMIP6 model and one SSP scenario (Methods, sections 2.1 and 2.2).
#
# Steps:
#   1. Read the bias-corrected active-layer depth z* of the CMIP6 model
#      (bias correction against ESA Permafrost_cci, 2000-2020, and limit to 0-5 m
#      are done in ALD_models_plot.R, section 3b)
#   2. Scale the land-cover-specific N profile n_org,conc(i, z) = a_i + b_i exp(-k_i z)
#      to the soil organic N stock N_org (Palmtag et al., 2022) between 0 and 3 m
#   3. Integrate n_org,conc from the surface to z* and divide by (1 - f_inorg)
#      -> total (organic + inorganic) N in the active layer, N_AL(x, y, t)
#
# The thawed N of the Methods is derived from N_AL in 4D_min_models.R:
#   N_thaw,cum(t) = N_AL(t) - mean of N_AL over 1850-1900   (N below the pre-industrial active layer)
#   N_thaw(t)     = N_thaw,cum(t) - N_thaw,cum(t-1)
#
# Usage:
#   Rscript N_thaw_models.R <ssp> <model>
#     ssp   = 126, 245, 370, 585
#     model = Nor, MRI, MIROC6, FGOALS, E3SM   (E3SM only for 370 and 585)
#
# Input:
#   output_data_final/ALD_corr_<ssp>_60N_<model>.nc   bias-corrected z* (m), written by ALD_models_plot.R
#   input_data/TN_30deg_corr.nc                         soil organic N stock N_org, 0-3 m (kg N m-2)
#   input_data/LC_60deg.nc                              MODIS land-cover classes (IGBP)
#
# Output (output_data_final/):
#   arctic_total_thawed_<ssp>_60N_<model>.nc   N_AL (kg N m-2), one layer per year
#
# Each model's z* is bias-corrected with its own 2000-2020 data against ESA CCI (ALD_models_plot.R).
#
# Run order of the workflow:
#   ALD_models_plot.R -> N_thaw_models.R -> 4D_min_models.R -> analysis scripts
# ==============================================================================

library(terra)
source("R_scripts/config.R")
# ------------------------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------------------------

# Command-line arguments: SSP and model
args  <- commandArgs(trailingOnly = TRUE)
ssp   <- args[1]
model <- args[2]
#ssp <- "585"; model <- "Nor"   # for interactive testing

valid_models <- c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM")
if (is.na(model) || !model %in% valid_models) stop("Model must be one of: ", paste(valid_models, collapse = ", "))

# Input and output paths
output_dir <- thaw_data_dir
z_star_path <- file.path(output_dir, paste0("ALD_corr_", ssp, "_60N_", model, ".nc"))   # from ALD_models_plot.R
if (!file.exists(z_star_path)) stop("Bias-corrected ALD file not found (run ALD_models_plot.R first): ", z_star_path)
dir.create(output_dir, showWarnings = FALSE)

# Settings
years_keep <- 1850:2099

# Soil organic N stock N_org (0-3 m, kg N m-2) and land cover, cropped to the study domain (60-90 N)
N_org      <- rast("input_data/TN_30deg_corr.nc", lyr = 1)
land_cover <- rast("input_data/LC_60deg.nc")
common_extent <- ext(-179.95, 179.95, 60, 90)
N_org      <- crop(N_org, common_extent)
land_cover <- crop(land_cover, common_extent)


# ------------------------------------------------------------------------------
# 2. Land-cover classes i and N profile parameters (Methods: Table "biomes", "n_profile")
# ------------------------------------------------------------------------------

# MODIS IGBP classes aggregated into the four land-cover classes
taiga_classes    <- c(1,2,3,4,5,8,9)
tundra_classes   <- c(6,7,10,12,14)
wetlands_classes <- 11
barren_classes   <- c(13,15,16)

# n_org,conc(i, z) = a_i + b_i * exp(-k_i * z)
#   a_i, b_i: kg N m-3 (shape; scaled to N_org below), k_i: m-1, z: m
#   wetlands: uniform with depth (k_i = 0)
params <- list(
  taiga  = c(a = 0.007, b = 0.097,  k = 2.7),
  tundra = c(a = 0.01,  b = 0.017,  k = 1.9),
  barren = c(a = 0,     b = 0.0161, k = 1.6)
)

# f_inorg: fraction of the total (organic + inorganic) soil N that is inorganic before thaw
f_inorg <- 0.01


# ------------------------------------------------------------------------------
# 3. Functions
# ------------------------------------------------------------------------------

# Scaling factor of the profile, so that  N_org = integral from 0 to 3 m of n_org,conc(i, z) dz
#   integral of (a + b exp(-k z)) from 0 to 3 m = 3 a + (b / k) (1 - exp(-3 k))
profile_scale <- function(N_org, a, b, k) {
  integral_0_3m <- 3 * a + (b / k) * (1 - exp(-3 * k))
  N_org / integral_0_3m
}

# Total N above z*:  N_AL = 1 / (1 - f_inorg) * integral from 0 to z* of n_org,conc(i, z) dz
#   integral of (a + b exp(-k z)) from 0 to z* = a z* + (b / k) (1 - exp(-k z*))
N_active_layer <- function(z_star, scale_i, a, b, k, f_inorg) {
  integral_0_zstar <- a * z_star + (b / k) * (1 - exp(-k * z_star))
  N_org_AL <- ifel(scale_i == 0, NA, scale_i * integral_0_zstar)    # organic N above z*
  N_org_AL / (1 - f_inorg)                                          # + inorganic N
}

# Wetlands: n_org,conc uniform with depth (N_org / 3 m), so the integral is n_org,conc * z*
N_active_layer_wetlands <- function(z_star, n_org_conc, f_inorg) {
  N_org_AL <- ifel(n_org_conc == 0, NA, n_org_conc * z_star)
  N_org_AL / (1 - f_inorg)
}

# Years of the raster layers, whether time() is stored as Date or as years
layer_years <- function(r) {
  tt <- time(r)
  if (inherits(tt, "Date") || inherits(tt, "POSIXt")) as.integer(format(tt, "%Y")) else as.integer(tt)
}


# ------------------------------------------------------------------------------
# 4. Load the bias-corrected z* (1850-2099) on the N_org grid
#    (written by ALD_models_plot.R, section 3b: bias against ESA CCI 2000-2020 removed,
#     limited to 0-5 m)
# ------------------------------------------------------------------------------

z_star <- crop(rast(z_star_path), common_extent)

# Keep the years 1850-2099; stop if any year is missing
years <- layer_years(z_star)
keep  <- which(years %in% years_keep)
if (length(keep) != length(years_keep)) {
  stop("ALD file does not contain all years 1850-2099 (found ", length(keep), " layers).")
}
z_star <- z_star[[keep]]
years  <- years[keep]

# Same 0.1 deg grid as N_org (already the case for files from ALD_models_plot.R)
if (!compareGeom(z_star, N_org, stopOnError = FALSE)) {
  cat("Resampling ALD to the N-data grid (nearest neighbour)\n")
  z_star <- resample(z_star, N_org, method = "near")
}
cat("Model:", model, "| SSP:", ssp, "\n")


# ------------------------------------------------------------------------------
# 5. N in the active layer, N_AL, per land-cover class i (Methods 2.2)
# ------------------------------------------------------------------------------

# Land-cover classes on the N_org grid
land_cover <- resample(land_cover, N_org, method = "near")

taiga_mask    <- land_cover %in% taiga_classes
tundra_mask   <- land_cover %in% tundra_classes
wetlands_mask <- land_cover == wetlands_classes
barren_mask   <- land_cover %in% barren_classes

# Profile scaling factor per class (wetlands: uniform concentration N_org / 3 m)
scale_taiga  <- profile_scale(N_org * taiga_mask,  params$taiga["a"],  params$taiga["b"],  params$taiga["k"])
scale_tundra <- profile_scale(N_org * tundra_mask, params$tundra["a"], params$tundra["b"], params$tundra["k"])
scale_barren <- profile_scale(N_org * barren_mask, params$barren["a"], params$barren["b"], params$barren["k"])
n_org_conc_wetlands <- (N_org * wetlands_mask) / 3

# Total (organic + inorganic) N between the surface and z*, for every year
N_AL_taiga    <- N_active_layer(z_star, scale_taiga,  params$taiga["a"],  params$taiga["b"],  params$taiga["k"],  f_inorg)
N_AL_tundra   <- N_active_layer(z_star, scale_tundra, params$tundra["a"], params$tundra["b"], params$tundra["k"], f_inorg)
N_AL_barren   <- N_active_layer(z_star, scale_barren, params$barren["a"], params$barren["b"], params$barren["k"], f_inorg)
N_AL_wetlands <- N_active_layer_wetlands(z_star, n_org_conc_wetlands, f_inorg)

# Cells outside a class are NA -> 0, so the four classes can be added
N_AL_taiga[is.na(N_AL_taiga)]       <- 0
N_AL_tundra[is.na(N_AL_tundra)]     <- 0
N_AL_barren[is.na(N_AL_barren)]     <- 0
N_AL_wetlands[is.na(N_AL_wetlands)] <- 0

N_AL <- N_AL_taiga + N_AL_tundra + N_AL_barren + N_AL_wetlands

# Keep land cells with N data (N_org > 0), but allow N_AL to be 0
domain_mask <- ifel(!is.na(N_org) & N_org > 0, 1, NA)
N_AL <- mask(N_AL, domain_mask)

# Time axis: one layer per year (dated 1 July)
terra::time(N_AL) <- as.Date(paste0(years, "-07-01"))


# ------------------------------------------------------------------------------
# 6. Output: one file per SSP and model
#    (file and variable names unchanged, as read by 4D_min_models.R and the analysis scripts)
# ------------------------------------------------------------------------------

# N_AL: total (organic + inorganic) N in the active layer, kg N m-2
writeCDF(
  N_AL,
  file.path(output_dir, paste0("arctic_total_thawed_", ssp, "_60N_", model, ".nc")),
  overwrite = TRUE, varname = "total_thawed_N",
  longname = "Total thawed soil nitrogen", unit = "kgN_m2"
)

cat("SSP", ssp, "model", model, "finished.\n")