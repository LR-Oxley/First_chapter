# ==============================================================================
# N_thaw_check.R
#
# Check of the N in the active layer, N_AL (Methods, section 2.2), for the
# present day (1995-2014) and for fixed depths. N_AL is computed with the same
# N profiles and formulas as N_thaw_models.R:
#
#   1. z* of each CMIP6 model, 1995-2014 mean, NOT bias-corrected
#   2. z* of each CMIP6 model, 1995-2014 mean, bias-corrected (the z* used in
#      the thaw and mineralisation runs, written by ALD_models_plot.R)
#   3. z* observed by ESA Permafrost_cci (2000-2020, the only period with observations)
#   4. z* = 3 m everywhere: depth to which the profile is scaled, so N_AL must
#      equal the soil N stock N_org (0-3 m) / (1 - f_inorg)
#   5. z* = 5 m everywhere: maximum depth of the model (N5)
#
# Expected: 2 is close to 3, but not equal: the bias correction matches the
# 2000-2020 mean of z* to ESA, while N_AL here is for 1995-2014 (and z* is limited
# to 0-5 m). 4 reproduces the soil N stock.
#
# Usage:
#   Rscript N_thaw_check.R [ssp]      ssp = 126, 245, 370, 585 (default 585)
#   (1995-2014 is historical, so the result is nearly the same for every SSP;
#    the SSP only sets which models are included and their bias correction)
#
# Input:
#   input_data/ALD_<ssp>/<model>_regrid_filled.nc       gap-filled model z* (m)
#   output_data_final/ALD_corr_<ssp>_60N_<model>.nc    bias-corrected z* (m), from ALD_models_plot.R
#   input_data/ESA_ALD_files/ESA_ALD_present_day.nc     ESA CCI z* (m; layer 1 = mean)
#   input_data/TN_30deg_corr.nc                         soil organic N stock N_org, 0-3 m (kg N m-2)
#   input_data/LC_60deg.nc                              MODIS land-cover classes (IGBP)
#
# Output (analysis/N_thaw_check/):
#   N_AL_check_per_model_<ssp>.csv    N_AL (Pg N) per model and case
#   N_AL_check_summary_<ssp>.csv      multi-model mean [min, max]
#
# Run order of the workflow:
#   ALD_models_plot.R -> N_thaw_models.R -> (this check) -> 4D_min_models.R -> analysis scripts
# ==============================================================================

library(terra)
source("R_scripts/config.R")

# ------------------------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
ssp  <- if (length(args) >= 1) args[1] else "585"

models <- if (ssp %in% c("370", "585")) c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM") else
  c("Nor", "MRI", "MIROC6", "FGOALS")
model_labels <- c(Nor = "NorESM2-LM", MRI = "MRI-ESM2-0", MIROC6 = "MIROC6",
                  FGOALS = "FGOALS-f3-L", E3SM = "E3SM-1-0")

z_star_raw_path  <- function(m) file.path(paste0("input_data/ALD_", ssp), paste0(m, "_regrid_filled.nc"))
z_star_corr_path <- function(m) file.path(thaw_data_dir, paste0("ALD_corr_", ssp, "_60N_", m, ".nc"))
esa_path         <- "input_data/ESA_ALD_files/ESA_ALD_present_day.nc"

present_period <- c(1995, 2014)          # present day, as in the other scripts (last 20 years of the historical run)
first_year     <- 1850

out_dir <- analysis_folder("N_thaw_check")   # tables: analysis/N_thaw_check

# Soil organic N stock N_org (0-3 m, kg N m-2) and land cover (60-90 N)
common_extent <- ext(-179.95, 179.95, 60, 90)
N_org      <- crop(rast("input_data/TN_30deg_corr.nc", lyr = 1), common_extent)
land_cover <- crop(rast("input_data/LC_60deg.nc"), common_extent)


# ------------------------------------------------------------------------------
# 2. Land-cover classes and N profile parameters (as in N_thaw_models.R)
# ------------------------------------------------------------------------------

taiga_classes    <- c(1, 2, 3, 4, 5, 8, 9)
tundra_classes   <- c(6, 7, 10, 12, 14)
wetlands_classes <- 11
barren_classes   <- c(13, 15, 16)

# n_org,conc(i, z) = a_i + b_i * exp(-k_i * z); wetlands uniform with depth
params <- list(
  taiga  = c(a = 0.007, b = 0.097,  k = 2.7),
  tundra = c(a = 0.01,  b = 0.017,  k = 1.9),
  barren = c(a = 0,     b = 0.0161, k = 1.6)
)

f_inorg <- 0.01


# ------------------------------------------------------------------------------
# 3. Functions (as in N_thaw_models.R)
# ------------------------------------------------------------------------------

# Scaling factor of the profile, so that N_org = integral from 0 to 3 m of n_org,conc(i, z) dz
profile_scale <- function(N_org, a, b, k) {
  integral_0_3m <- 3 * a + (b / k) * (1 - exp(-3 * k))
  N_org / integral_0_3m
}

# Total N above z*:  N_AL = 1 / (1 - f_inorg) * integral from 0 to z* of n_org,conc(i, z) dz
N_active_layer <- function(z_star, scale_i, a, b, k, f_inorg) {
  integral_0_zstar <- a * z_star + (b / k) * (1 - exp(-k * z_star))
  N_org_AL <- ifel(scale_i == 0, NA, scale_i * integral_0_zstar)
  N_org_AL / (1 - f_inorg)
}

N_active_layer_wetlands <- function(z_star, n_org_conc, f_inorg) {
  N_org_AL <- ifel(n_org_conc == 0, NA, n_org_conc * z_star)
  N_org_AL / (1 - f_inorg)
}

# Years of the raster layers (Date, years, or consecutive years from 1850 if no time is stored)
layer_years <- function(r) {
  tt  <- time(r)
  yrs <- if (inherits(tt, "Date") || inherits(tt, "POSIXt")) as.integer(format(tt, "%Y")) else as.integer(tt)
  if (length(yrs) != nlyr(r) || any(is.na(yrs))) yrs <- first_year + seq_len(nlyr(r)) - 1
  yrs
}

# Mean z* over the present-day period, on the N_org grid
present_mean <- function(path) {
  z  <- crop(rast(path), common_extent)
  yr <- layer_years(z)
  z  <- mean(z[[which(yr >= present_period[1] & yr <= present_period[2])]], na.rm = TRUE)
  if (!compareGeom(z, N_org, stopOnError = FALSE)) z <- resample(z, N_org, method = "near")
  z
}


# ------------------------------------------------------------------------------
# 4. Profile scaling per land-cover class
# ------------------------------------------------------------------------------

land_cover <- resample(land_cover, N_org, method = "near")

taiga_mask    <- land_cover %in% taiga_classes
tundra_mask   <- land_cover %in% tundra_classes
wetlands_mask <- land_cover == wetlands_classes
barren_mask   <- land_cover %in% barren_classes

scale_taiga  <- profile_scale(N_org * taiga_mask,  params$taiga["a"],  params$taiga["b"],  params$taiga["k"])
scale_tundra <- profile_scale(N_org * tundra_mask, params$tundra["a"], params$tundra["b"], params$tundra["k"])
scale_barren <- profile_scale(N_org * barren_mask, params$barren["a"], params$barren["b"], params$barren["k"])
n_org_conc_wetlands <- (N_org * wetlands_mask) / 3

domain_mask <- ifel(!is.na(N_org) & N_org > 0, 1, NA)
area_m2     <- cellSize(N_org, unit = "m")

# Pan-Arctic N_AL (Pg N) for a given z* raster
N_AL_total_Pg <- function(z_star) {
  parts <- list(
    N_active_layer(z_star, scale_taiga,  params$taiga["a"],  params$taiga["b"],  params$taiga["k"],  f_inorg),
    N_active_layer(z_star, scale_tundra, params$tundra["a"], params$tundra["b"], params$tundra["k"], f_inorg),
    N_active_layer(z_star, scale_barren, params$barren["a"], params$barren["b"], params$barren["k"], f_inorg),
    N_active_layer_wetlands(z_star, n_org_conc_wetlands, f_inorg)
  )
  parts <- lapply(parts, function(p) { p[is.na(p)] <- 0; p })
  N_AL  <- mask(Reduce(`+`, parts), domain_mask)
  global(N_AL * area_m2, "sum", na.rm = TRUE)[1, 1] / 1e12
}


# ------------------------------------------------------------------------------
# 5. N_AL for the five cases
# ------------------------------------------------------------------------------

rows <- list()

# 1-2: CMIP6 models, raw and bias-corrected z*
for (m in models) {
  if (!file.exists(z_star_raw_path(m)) || !file.exists(z_star_corr_path(m))) {
    warning("Missing z* file for ", m, ", skipped"); next
  }
  cat("Model", model_labels[[m]], "\n")
  rows[[length(rows) + 1]] <- data.frame(
    case  = c("CMIP6, not bias-corrected", "CMIP6, bias-corrected"),
    model = model_labels[[m]],
    N_AL_Pg = c(N_AL_total_Pg(present_mean(z_star_raw_path(m))),
                N_AL_total_Pg(present_mean(z_star_corr_path(m))))
  )
}

# 3: ESA CCI
z_star_esa <- crop(rast(esa_path, lyr = 1), common_extent)
if (!compareGeom(z_star_esa, N_org, stopOnError = FALSE)) z_star_esa <- resample(z_star_esa, N_org, method = "near")

# 4-5: fixed depths
z_3m <- ifel(!is.na(domain_mask), 3, NA)
z_5m <- ifel(!is.na(domain_mask), 5, NA)

rows[[length(rows) + 1]] <- data.frame(
  case    = c("ESA CCI", "z* = 3 m", "z* = 5 m"),
  model   = NA,
  N_AL_Pg = c(N_AL_total_Pg(z_star_esa), N_AL_total_Pg(z_3m), N_AL_total_Pg(z_5m))
)

per_model <- do.call(rbind, rows)
write.csv(per_model, file.path(out_dir, paste0("N_AL_check_per_model_", ssp, ".csv")), row.names = FALSE)


# ------------------------------------------------------------------------------
# 6. Summary: multi-model mean [min, max]
# ------------------------------------------------------------------------------

fmt_range <- function(x, digits = 2) {
  if (length(x) < 2) return(sprintf(paste0("%.", digits, "f"), mean(x)))
  sprintf(paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]"), mean(x), min(x), max(x))
}

cases   <- unique(per_model$case)
summary_df <- data.frame(
  case     = cases,
  n_models = sapply(cases, function(cs) sum(per_model$case == cs & !is.na(per_model$model))),
  N_AL_Pg  = sapply(cases, function(cs) fmt_range(per_model$N_AL_Pg[per_model$case == cs])),
  row.names = NULL
)

cat("\n=== N in the active layer, N_AL (Pg N), SSP", ssp, "| present day =",
    present_period[1], "-", present_period[2], "===\n")
print(summary_df, row.names = FALSE)
write.csv(summary_df, file.path(out_dir, paste0("N_AL_check_summary_", ssp, ".csv")), row.names = FALSE)

# z* = 3 m must reproduce the soil N stock of the cells that have a land-cover class
classified     <- taiga_mask | tundra_mask | wetlands_mask | barren_mask
N_org_total_Pg <- global(mask(N_org, domain_mask) * area_m2, "sum", na.rm = TRUE)[1, 1] / 1e12
N_org_class_Pg <- global(mask(N_org * classified, domain_mask) * area_m2, "sum", na.rm = TRUE)[1, 1] / 1e12
cat("\nCheck: N_org (0-3 m) / (1 - f_inorg), cells with a land-cover class =",
    round(N_org_class_Pg / (1 - f_inorg), 2), "Pg N; N_AL with z* = 3 m =",
    round(per_model$N_AL_Pg[per_model$case == "z* = 3 m"], 2), "Pg N (should be equal)\n")
cat("       N_org in cells without a land-cover class (not counted in N_AL):",
    round(N_org_total_Pg - N_org_class_Pg, 2), "Pg N\n")