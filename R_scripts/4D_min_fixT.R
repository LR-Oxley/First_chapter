# ==============================================================================
# 4D_min_fixT.R
#
# FIXED-TEMPERATURE (fixT) version of 4D_min_models.R, for one CMIP6 model and
# one SSP. Used to separate the effect of soil warming on the mineralisation
# rate from the effect of active-layer deepening (4D_min_fixT_analysis.R).
#
# Identical to 4D_min_models.R except for the temperature used in the
# mineralisation RATE:
#   - thaw stays transient: the same N_thaw input, and a layer only mineralises
#     in months when it is thawed in the transient soil temperature
#     (frozen/thawed gating and thaw-season length unchanged)
#   - xi_T is calculated with the 1850-1900 monthly soil-temperature climatology
#     of each depth layer (section 8b), at least 0 deg C, so a thawed layer
#     mineralises at least at the 0 deg C rate
#
# Temperature effect = transient run (4D_min_models.R) - this run
#
# Other differences from 4D_min_models.R:
#   - output folder output_data_fixT/<model>_2perc_fixT/
#   - yearly NetCDF maps of section 10 off by default (write_yearly_rasters <- FALSE)
#   - the year-1 block in section 10 appears once (the two copies in
#     4D_min_models.R are identical, so results do not change)
#   - the depth-resolved pool at the end of 2099 is not returned (no spin-out)
#
# Usage:
#   Rscript 4D_min_fixT.R <ssp> <model>      e.g. Rscript 4D_min_fixT.R 585 Nor
#     ssp   = 126, 245, 370, 585
#     model = Nor, MRI, MIROC6, FGOALS, E3SM   (E3SM only for 370 and 585)
#
# Run order of the workflow:
#   ALD_models_plot.R -> N_thaw_models.R -> 4D_min_models.R and 4D_min_fixT.R
#     -> 4D_min_fixT_analysis.R
#
# What the script does (symbols as in the Methods):
#   1. Thawed N relative to the pre-industrial active layer:
#        N_thaw,cum(t) = N_AL(t) - mean of N_AL over 1850-1900
#      where N_AL is the total N in the active layer (from N_thaw_models.R).
#      The annual change N_thaw(t) = N_thaw,cum(t) - N_thaw,cum(t-1) is the N
#      thawing in year t (negative if the active layer becomes shallower).
#   2. N_thaw is split into
#        - pre-thaw inorganic N:  N_thaw,inorg = f_inorg * N_thaw,
#          released evenly over June-August, and
#        - organic N: (1 - f_inorg) * N_thaw, added to the organic pool N_thaw,org.
#      The organic N is distributed over the soil layers d (down to 5 m) in
#      proportion to the N profile n_org,conc(i, z) within the depth band between
#      last year's and this year's z*.
#   3. Every month, each layer of the pool is mineralised:
#        N_min = k_base / 12 * xi_env * N_thaw,org,   xi_env = xi_T * xi_theta
#      xi_T:     peaked Arrhenius function of the monthly soil temperature,
#                normalised to 1 at T_ref = 25 deg C, 0 in frozen layers
#      xi_theta: function of the mean relative soil moisture (constant in time
#                and with depth)
#   4. Total mobilised inorganic N: N_inorg = N_thaw,inorg + sum over d of N_min
#
# Variable names in the code follow the Methods notation (a comma in the symbol
# becomes an underscore, e.g. N_thaw,org -> N_thaw_org):
#   thawed_total / permafrost_total_thawed          N_AL
#   ALD                                             z* (bias-corrected)
#   thawed_N_annual_change / new_thawed_total_N     N_thaw
#   f_inorg                                         f_inorg
#   N_thaw_org                                      N_thaw,org(x, y, d)
#   k_base (k_base_monthly = k_base / 12)           k_base (per year)
#   xi_T (g_T: Arrhenius term before normalising)   xi_T
#   xi_theta                                        xi_theta
#   xi_env                                          xi_env
#   N_min_*                                         N_min
#   N_thaw_inorg_*                                  N_thaw,inorg
#   N_inorg_*                                       N_inorg
#
# Columns of the monthly diagnostics CSV (also in Methods notation):
#   N_min_pg_monthly, N_inorg_pg_monthly, N_thaw_inorg_pg_monthly   monthly fluxes (Pg N)
#   N_thaw_pg       annual N_thaw (Pg N yr-1, repeated in every month of the year)
#   N_thaw_org_pg   organic pool N_thaw,org at the end of the year (Pg N)
#   xi_T_mean_monthly, xi_T_pool_weighted_mean, xi_theta_mean_monthly,
#   xi_env_pool_weighted_mean, xi_env_depth_unweighted_mean   area-weighted modifiers (-)
# (CSVs from earlier runs use the old names mineralised_*, total_inorg_*, pre_thaw_inorg_available,
#  thawed_N_annual_change_pg, organic_pool_remaining_pg, k_*; analysis_csv_models.R reads both.)
# NetCDF output file names are unchanged.
#
# Input:
#   output_data_filled/arctic_total_thawed_<ssp>_60N_<model>.nc   N_AL (kg N m-2), from N_thaw_models.R
#   output_data_filled/ALD_corr_<ssp>_60N_<model>.nc              z* (m), from ALD_models_plot.R
#   input_data/mean_verttemp_ssp<ssp>_60deg.nc                     monthly soil temperature by depth (K)
#   input_data/sm_<ssp>_60deg.nc                                   relative soil moisture
#   input_data/LC_60deg.nc                                         MODIS land-cover classes
#
# Output (in <out_base>/<model>_2perc_baseline/):
#   arctic_monthly_diagnostics_w_temp<ssp>_1850_2100.csv    monthly pan-Arctic totals and means
#                                                            (main input of the analysis scripts)
#   depth_distribution_conservation_check_<ssp>_1850_2099.csv   check of the depth distribution
#   depth_distribution_organic_pool_<ssp>_1850_2099.csv     newly thawed organic N per layer
#   arctic_*_yearly_<ssp>_<model>_1850_2099_w_temp.nc       yearly maps (thawed N, organic pool, ...)
#   yearly_nc_<ssp>/arctic_*_<ssp>_<year>.nc                monthly maps for every year
#   logs/                                                    log file of the run
#   <out_base>/temp_climatology/                             cached 1850-1900 soil-temperature
#                                                            climatology (one file per SSP and month)
# ==============================================================================
terra::gdal(drivers = TRUE)

library(terra)
library(dplyr)
library(ggplot2)
source("R_scripts/config.R")

# ------------------------------------------------------------------------------
# 0. Setup: command-line arguments, output folders and log file
# ------------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
ssp <- args[1]

model <- args[2]                                      # Nor, MRI, MIROC6, FGOALS, E3SM
valid_models <- c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM")
if (is.na(model) || !model %in% valid_models) stop("Model must be one of: ", paste(valid_models, collapse = ", "))
run <- model                                          # used in all file names below

# output folders: one per model; monthly maps of every year in yearly_nc_<ssp>/
out_base <- fixT_runs_dir
out_dir  <- file.path(out_base, paste0(run, "_2perc_fixT"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_dir_yearly <- file.path(out_dir, paste0("yearly_nc_", ssp))
dir.create(out_dir_yearly, recursive = TRUE, showWarnings = FALSE)


# log file: everything printed to the console is also written to logs/
log_dir <- "logs"
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(
  log_dir,
  paste0("arctic_mineralisation_fixT_w_sm_", run, "_", ssp, "_",
         format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)


log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, append = TRUE, type = "message")

start_time <- Sys.time()


cat("====================================================\n")
cat("STARTED SCRIPT\n")
cat("Time:", as.character(start_time), "\n")
cat("SSP:", ssp, "\n")
cat("Model:", model, "\n")
cat("Temperature: xi_T from the 1850-1900 climatology (fixT)\n")
cat("====================================================\n")
on.exit({
  end_time <- Sys.time()
  cat("====================================================\n")
  cat("SCRIPT FINISHED\n")
  cat("End:", as.character(end_time), "\n")
  cat("Runtime:", as.character(end_time - start_time), "\n")
  cat("Log file:", log_file, "\n")
  cat("====================================================\n")
  sink(type = "message")
  sink()
  close(log_con)
}, add = TRUE)

# ------------------------------------------------------------------------------
# 1. Parameters (Methods, Table of mineralisation parameters)
# ------------------------------------------------------------------------------

# k_base: baseline mineralisation rate (yr-1) under optimal conditions (25 deg C, optimal moisture);
# about 1-3 % of the N in soil organic matter is mineralised per year

k_base <- 0.02
# (converted to a monthly rate, k_base / 12, in the main calculation)

# temperature modifier xi_T: peaked Arrhenius function
# activation and deactivation energy (J mol-1), optimum temperature (deg C)
Ea_nitrification <- 80000
Ed_nitrification <- 200000
t_opt_C <- 28

# f_inorg: fraction of the thawed total N that is already inorganic before thaw
# (within the observed range of 0.01-3 %; Shaver et al. 1992, Buckeridge et al. 2010)
f_inorg <-0.01
f_org <- 1 - f_inorg

# simulation period
simulation_years <- 1850:2099
start_year <- min(simulation_years)

# pre-industrial baseline: thawed N is counted relative to the 1850-1900 mean
baseline_start <- 1850
baseline_end <- 1900

# reference temperature of k_base (xi_T = 1 at T_ref_C) and optimum relative soil moisture
T_ref_C <- 25
theta_ref <- 0.65

# fixT: reference period of the soil-temperature climatology used for xi_T
clim_start <- 1850
clim_end   <- 1900

# yearly NetCDF maps of section 10 (12 layers per year and variable); FALSE if only
# the pan-Arctic diagnostics CSV is needed (saves time and disk)
write_yearly_rasters <- FALSE

# soil profile down to 5 m: z* and the soil layers are limited to this depth
profile_depth_max <- 5


# ------------------------------------------------------------------------------
# 2. File paths
# ------------------------------------------------------------------------------

# N in the active layer (N_thaw_models.R) and bias-corrected z* (ALD_models_plot.R),
# one file per SSP and model (must be the same files as used by the transient run, 4D_min_models.R)
thaw_dir <- thaw_data_dir
ald_file    <- file.path(thaw_dir, paste0("ALD_corr_", ssp, "_60N_", model, ".nc"))
thawed_file <- file.path(thaw_dir, paste0("arctic_total_thawed_", ssp, "_60N_", model, ".nc"))
for (f in c(ald_file, thawed_file)) if (!file.exists(f)) stop("Input file not found: ", f)

# monthly soil temperature by depth (K) and relative soil moisture
temp_file  <- paste0("input_data/mean_verttemp_ssp", ssp, "_60deg.nc")
theta_file <- paste0("input_data/sm_", ssp, "_60deg.nc")
common_extent <- ext(-179.95, 179.95, 60, 90)

cat("ALD file:   ", ald_file, "\n")
cat("Thawed file:", thawed_file, "\n")


# Fill NA cells of a raster with the mean of their neighbours (focal window w x w),
# repeated up to max_iter times; used for gaps in the soil moisture field
fill_na_focal <- function(r, max_iter = 10, w = 3) {
  # w = window size (3 = 3x3 focal window); increase if gaps are larger
  r_filled <- r
  
  for (iter in seq_len(max_iter)) {
    
    na_before <- global(is.na(r_filled), "sum", na.rm = TRUE)[,1]
    
    if (all(na_before == 0)) {
      cat("No NAs left after", iter - 1, "iterations.\n")
      break
    }
    
    # focal mean of the 8 (or more) neighbors, ignoring NA
    filled_vals <- terra::focal(
      r_filled,
      w = w,
      fun = "mean",
      na.policy = "only",   # only fill cells that are currently NA
      na.rm = TRUE
    )
    
    r_filled <- terra::cover(r_filled, filled_vals)
    
    cat("Iteration", iter, "- NAs remaining per layer:",
        paste(global(is.na(r_filled), "sum", na.rm = TRUE)[,1], collapse = ", "),
        "\n")
  }
  
  r_filled
}

# ------------------------------------------------------------------------------
# 3. Load data and check the grids
# ------------------------------------------------------------------------------

cat("Loading rasters...\n")

# thawed N (N_AL) and z*, one layer per year
ALD          <- crop(rast(ald_file), common_extent)
thawed_total <- crop(rast(thawed_file), common_extent)

if (nlyr(ALD) != nlyr(thawed_total)) {
  stop("ALD and thawed N files have different numbers of layers.")
}

# land mask: cells with thawed-N data (plots in this section are quick-look checks only)
land_mask <- !is.na(thawed_total[[nlyr(thawed_total)]])
plot(land_mask)

temp_full <- rast(temp_file)
plot(temp_full[[2]])

crs(temp_full) <- crs(thawed_total)

# soil moisture: crop, fill gaps, put on the thawed-N grid

theta <- rast(theta_file)
theta <- crop(theta, common_extent)

cat("Gap-filling theta before resampling...\n")
theta <- fill_na_focal(theta, max_iter = 20, w = 3)

theta <- resample(theta, thawed_total, method = "bilinear")
crs(theta) <- crs(thawed_total)
plot(theta[[2]])

# land cover on the thawed-N grid
LC <- rast("input_data/LC_60deg.nc")
LC <- crop(LC, common_extent)
LC <- resample(LC, thawed_total[[1]], method = "near")
plot(LC)
cat("Initial raster info:\n")
print(ALD)
print(thawed_total)
print(temp_full)
print(LC)

# all inputs must be on the same grid (TRUE)
cat("Geometry check temp vs thawed:\n")
print(compareGeom(LC[[1]], thawed_total[[1]], stopOnError = FALSE))
cat("Geometry check temp_full vs thawed:\n")
print(compareGeom(temp_full[[1]], thawed_total[[1]], stopOnError = FALSE))
cat("Geometry check ALD vs thawed:\n")
print(compareGeom(ALD[[1]], thawed_total[[1]], stopOnError = FALSE))
cat("Geometry check theta vs thawed:\n")
print(compareGeom(theta[[1]], thawed_total[[1]], stopOnError = FALSE))


# check: share of land cells where z* reaches the 5 m limit, per year
frac_capped <- sapply(seq_len(nlyr(ALD)), function(i) {
  global(ALD[[i]] >= profile_depth_max, "mean", na.rm = TRUE)[1,1]
})
plot(start_year:(start_year+length(frac_capped)-1), frac_capped, type = "l",
     xlab = "Year", ylab = "Fraction of land cells with ALD >= profile_depth_max")

# ---- 3b. Soil temperature: remove duplicated months ----
# The layers of temp_full are ordered month by month, with all depth layers of one month
# after each other (month 1: depth 1 ... N, month 2: depth 1 ... N, ...).
# If a month appears twice (e.g. at the transition historical -> scenario), its second
# block of depth layers is removed.
n_depths_full <- length(unique(as.numeric(depth(temp_full))))
dates_layer <- as.Date(time(temp_full))
dates_month_all <- dates_layer[seq(1, length(dates_layer), by = n_depths_full)]

cat("Monthly blocks before cleaning:", length(dates_month_all), "\n")
cat("Unique monthly dates:", length(unique(dates_month_all)), "\n")
cat("Duplicates:", sum(duplicated(dates_month_all)), "\n")

keep_month_blocks <- which(!duplicated(dates_month_all))

keep_layers <- unlist(lapply(keep_month_blocks, function(j) {
  ((j - 1) * n_depths_full + 1):(j * n_depths_full)
}))

temp_full <- temp_full[[keep_layers]]

cat("Layers after removing duplicate months:", nlyr(temp_full), "\n")

dates_layer <- as.Date(time(temp_full))

dates_month_all <- dates_layer[seq(1, length(dates_layer), by = n_depths_full)]

sum(duplicated(dates_month_all))

# ---- 3c. Optional test mode: run on a small region only (set test_mode <- TRUE) ----

test_mode <- FALSE

if (test_mode) {
  
  cat("RUNNING SMALL REGION TEST MODE\n")
  
  test_ext <- ext(90, 90.3, 75, 75.3)
  
  ALD <- crop(ALD, test_ext)
  thawed_total <- crop(thawed_total, test_ext)
  temp_full <- crop(temp_full, test_ext)
  LC <- crop(LC, test_ext)
  
  cat("Small-region raster checks:\n")
  print(ALD)
  print(thawed_total)
  print(temp_full)
  print(LC)
}

# Year of each layer (from the time axis; if missing, counted from first_year)
layer_years <- function(r, first_year = 1850) {
  tt <- time(r)
  yrs <- if (inherits(tt, "Date") || inherits(tt, "POSIXt")) as.integer(format(tt, "%Y")) else as.integer(tt)
  if (length(yrs) != nlyr(r) || any(is.na(yrs))) yrs <- first_year + seq_len(nlyr(r)) - 1
  yrs
}

# ------------------------------------------------------------------------------
# 4. Keep the simulation years (1850-2099) of thawed N and z*
# ------------------------------------------------------------------------------

thawed_years <- layer_years(thawed_total)     # instead of as.numeric(format(time(thawed_total), "%Y"))

years_to_keep <- which(
  thawed_years >= min(simulation_years) &
    thawed_years <= max(simulation_years)
)

if (length(years_to_keep) == 0) {
  stop("No thawed_total layers found for 1850–2014.")
}

thawed_total <- thawed_total[[years_to_keep]]

ALD_years    <- layer_years(ALD)              # instead of as.numeric(format(time(ALD), "%Y"))

ALD_idx <- which(
  ALD_years >= min(simulation_years) &
    ALD_years <= max(simulation_years)
)

if (length(ALD_idx) == 0) {
  stop("No ALD layers found for 1850–2014.")
}

ALD <- ALD[[ALD_idx]]

if (nlyr(ALD) != nlyr(thawed_total)) {
  stop("ALD and thawed_total do not have the same number of yearly layers.")
}

cat("Subset thawed_total to", nlyr(thawed_total), "layers.\n")
cat("Subset ALD to", nlyr(ALD), "layers.\n")

# ------------------------------------------------------------------------------
# 4b. Check: thawed N relative to the 1850-1900 baseline (pan-Arctic, plots only)
#     The baseline used in the simulation is computed again in section 10.
# ------------------------------------------------------------------------------

cat("Correcting thawed N relative to 1850–1900 mean baseline...\n")

thawed_years <- layer_years(thawed_total)

baseline_idx <- which(
  thawed_years >= baseline_start &
    thawed_years <= baseline_end
)

if (length(baseline_idx) == 0) {
  stop("No baseline years found in thawed_total.")
}

land_mask <- !is.na(thawed_total[[nlyr(thawed_total)]])

baseline_thawed_N <- app(
  terra::mask(thawed_total[[baseline_idx]], land_mask),
  mean,
  na.rm = TRUE
)


baseline_thawed_N <- terra::mask(baseline_thawed_N, land_mask)

thawed_permafrost_N <- thawed_total - baseline_thawed_N

thawed_permafrost_N <- terra::mask(
  thawed_permafrost_N,
  land_mask
)

cat("Baseline thawed N range:\n")
print(global(baseline_thawed_N, range, na.rm = TRUE))

cat("Corrected thawed permafrost N range:\n")
print(global(thawed_permafrost_N, range, na.rm = TRUE))

# pan-Arctic totals (Pg N) for the check plots
area_rast <- cellSize(thawed_permafrost_N[[1]], unit="m")

thawed_permafrost_pg <- terra::global(
  thawed_permafrost_N * area_rast,
  "sum",
  na.rm = TRUE
)[, 1] / 1e12

thawed_permafrost_df <- data.frame(
  Year = layer_years(thawed_total),
  thawed_permafrost_Pg = thawed_permafrost_pg
)

p_thawed_permafrost <- ggplot(
  thawed_permafrost_df,
  aes(x = Year, y = thawed_permafrost_Pg)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.2) +
  theme_bw() +
  labs(
    title = "Baseline-corrected thawed permafrost N",
    subtitle = "Relative to 1850–1900 mean thawed N",
    x = "Year",
    y = "Thawed permafrost N (Pg N)"
  )

print(p_thawed_permafrost)

library(dplyr)
library(ggplot2)

thawed_permafrost_df <- thawed_permafrost_df %>%
  arrange(Year) %>%
  mutate(
    annual_change_Pg = thawed_permafrost_Pg - lag(thawed_permafrost_Pg),
    annual_positive_change_Pg = pmax(annual_change_Pg, 0)
  )

p_annual_change <- ggplot(
  thawed_permafrost_df,
  aes(x = Year, y = annual_change_Pg)
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_col() +
  theme_bw() +
  labs(
    title = "Annual change in baseline-corrected thawed permafrost N",
    subtitle = "Year-to-year difference in thawed permafrost N pool",
    x = "Year",
    y = expression("Annual change (Pg N yr"^{-1}*")")
  )

print(p_annual_change)

p_positive_change <- ggplot(
  thawed_permafrost_df,
  aes(x = Year, y = annual_positive_change_Pg)
) +
  geom_col() +
  theme_bw() +
  labs(
    title = "Annual newly thawed permafrost N increment",
    subtitle = "Only positive year-to-year increases",
    x = "Year",
    y = expression("Positive annual increment (Pg N yr"^{-1}*")")
  )

print(p_positive_change)

# ------------------------------------------------------------------------------
# 5. Soil temperature: depth layers down to 5 m and months of the simulation period
# ------------------------------------------------------------------------------

n_depths_full <- length(unique(as.numeric(depth(temp_full))))
all_depth_vals <- as.numeric(depth(temp_full))[1:n_depths_full]

depth_keep <- which(all_depth_vals <= profile_depth_max)

depth_vals <- all_depth_vals[depth_keep]
n_depths <- length(depth_vals)

temp_dates_raw <- as.Date(time(temp_full))
plot(temp_full[[2]])
temp_dates_all <- temp_dates_raw[
  seq(1, length(temp_dates_raw), by = n_depths_full)
]

temp_years_all <- as.integer(format(temp_dates_all, "%Y"))

temp_idx_months <- which(temp_years_all %in% simulation_years)

temp_month_dates <- temp_dates_all[temp_idx_months]
n_months <- length(temp_month_dates)

cat("Using", n_depths, "depth layers and", n_months, "months.\n")
print(depth_vals)

# ------------------------------------------------------------------------------
# 6. Helper functions
# ------------------------------------------------------------------------------

# Peaked Arrhenius temperature response g(T) (Methods); temp_C in deg C
peaked_arrhenius <- function(temp_C, Ea, Ed, t_opt_C = 28) {
  R_gas <- 8.314462618
  
  temp_K <- temp_C + 273.15
  t_opt_K <- t_opt_C + 273.15
  
  hlp1 <- temp_K - t_opt_K
  hlp2 <- temp_K * t_opt_K * R_gas
  
  numerator <- Ed * exp(Ea * hlp1 / hlp2)
  denominator <- Ed - Ea * (1 - exp(Ed * hlp1 / hlp2))
  
  numerator / denominator
}

# Layer indices in temp_full of the selected depths for one month of the simulation
get_temp_layers_from_full <- function(month_index_selected,
                                      temp_idx_months,
                                      n_depths_full,
                                      depth_keep) {
  
  month_index_full <- temp_idx_months[month_index_selected]
  
  ((month_index_full - 1) * n_depths_full) + depth_keep
}

# Boundaries of the soil layers: 0 at the top, midway between the layer midpoints,
# profile_depth_max (5 m) at the bottom
get_depth_bounds <- function(depth_mid, max_depth) {
  depth_bounds <- numeric(length(depth_mid) + 1)
  depth_bounds[1] <- 0
  
  for (i in 2:length(depth_mid)) {
    depth_bounds[i] <- (depth_mid[i - 1] + depth_mid[i]) / 2
  }
  
  # always fix the bottom boundary at max_depth, regardless of
  # what the midpoint-extrapolation would have given
  depth_bounds[length(depth_bounds)] <- max_depth
  
  # safety: clip any interior bound that somehow exceeds max_depth
  depth_bounds[depth_bounds > max_depth] <- max_depth
  
  depth_bounds
}

# Integral of the N profile shape a + b exp(-k z) between the depths z1 and z2
profile_integral_raster <- function(z1, z2, a, b, k) {
  a * (z2 - z1) + (b / k) * (exp(-k * z1) - exp(-k * z2))
}

# Layer indices of one month in a stack with n_depths layers per month
get_month_depth_layers <- function(month_index, n_depths) {
  ((month_index - 1) * n_depths + 1):(month_index * n_depths)
}

# Name the layers by year and set the time axis (1 July of each year)
prepare_yearly_raster <- function(r, start_year = 1850) {
  n <- nlyr(r)
  yrs <- start_year:(start_year + n - 1)
  names(r) <- as.character(yrs)
  time(r) <- as.Date(paste0(yrs, "-07-01"))
  r
}

# ------------------------------------------------------------------------------
# 7. Land cover, N profile and distribution of thawed N over the soil layers
# ------------------------------------------------------------------------------

# MODIS IGBP classes aggregated into taiga, tundra, wetlands and barren

taiga_classes <- c(1, 2, 3, 4, 5, 8, 9)
tundra_classes <- c(6, 7, 10, 12, 14)
wetlands_classes <- 11
barren_classes <- c(13, 15, 16)

# N profile n_org,conc(i, z) = a_i + b_i exp(-k_i z) per class (as in N_thaw_models.R);
# wetlands: uniform with depth
params <- list(
  taiga  = c(a = 0.007, b = 0.097,  k = 2.7),
  tundra = c(a = 0.010, b = 0.017,  k = 1.9),
  barren = c(a = 0.000, b = 0.0161, k = 1.6)
)

# soil-layer boundaries and thicknesses; the thickness weights are only used for
# depth-averaged diagnostics of xi_T and xi_env
depth_bounds <- get_depth_bounds(depth_vals, max_depth = profile_depth_max)

cat("Depth bounds used:\n")
print(depth_bounds)

depth_thickness <- diff(depth_bounds)

depth_weights <- depth_thickness / sum(depth_thickness)

# Thickness-weighted mean over the depth layers, ignoring NA layers (diagnostics)
weighted_depth_mean <- function(r_stack, weights) {
  
  if (nlyr(r_stack) != length(weights)) {
    stop("Number of raster layers and depth weights do not match.")
  }
  
  weighted_sum <- r_stack[[1]] * 0
  weight_sum <- r_stack[[1]] * 0
  
  for (d in seq_len(nlyr(r_stack))) {
    
    valid <- !is.na(r_stack[[d]])
    
    weighted_sum <- weighted_sum + terra::ifel(
      valid,
      r_stack[[d]] * weights[d],
      0
    )
    
    weight_sum <- weight_sum + terra::ifel(
      valid,
      weights[d],
      0
    )
  }
  
  out <- weighted_sum / weight_sum
  out <- terra::ifel(weight_sum > 0, out, NA)
  
  out
}

cat("Depth thicknesses used for temperature weighting:\n")

print(depth_thickness)

cat("Depth weights used for temperature weighting:\n")

print(depth_weights)

# Depth distribution of thawed N:
# For each soil layer d, the N between the depths previous_ALD and current_ALD that lies
# in this layer (integral of the N profile of the cell's land-cover class). Returns weights
# per layer that add up to 1 (0 everywhere if there is no band, e.g. z* did not change).
make_depth_weights_ALD_annual_change <- function(previous_ALD,
                                                 current_ALD,
                                                 LC,
                                                 depth_bounds,
                                                 n_depths,
                                                 params,
                                                 profile_depth_max,
                                                 land_mask) {
  
  previous_ALD <- terra::ifel(
    previous_ALD > profile_depth_max,
    profile_depth_max,
    previous_ALD
  )
  
  current_ALD <- terra::ifel(
    current_ALD > profile_depth_max,
    profile_depth_max,
    current_ALD
  )
  
  # depth band between last year's and this year's z* (either can be the deeper one)
  band_lo <- terra::ifel(previous_ALD < current_ALD, previous_ALD, current_ALD)  # min
  band_hi <- terra::ifel(previous_ALD > current_ALD, previous_ALD, current_ALD)  # max
  
  taiga_mask <- LC %in% taiga_classes
  tundra_mask <- LC %in% tundra_classes
  wetlands_mask <- LC %in% wetlands_classes
  barren_mask <- LC %in% barren_classes
  
  layer_mass_list <- vector("list", n_depths)
  
  for (d in seq_len(n_depths)) {
    
    z1_layer <- depth_bounds[d]
    z2_layer <- depth_bounds[d + 1]
    
    z1 <- terra::ifel(band_lo > z1_layer, band_lo, z1_layer)
    z2 <- terra::ifel(band_hi < z2_layer, band_hi, z2_layer)
    
    valid_overlap <- z2 > z1
    
    taiga_mass <- profile_integral_raster(
      z1, z2,
      params$taiga["a"],
      params$taiga["b"],
      params$taiga["k"]
    )
    
    tundra_mass <- profile_integral_raster(
      z1, z2,
      params$tundra["a"],
      params$tundra["b"],
      params$tundra["k"]
    )
    
    barren_mass <- profile_integral_raster(
      z1, z2,
      params$barren["a"],
      params$barren["b"],
      params$barren["k"]
    )
    
    wetland_mass <- z2 - z1
    
    layer_mass <- terra::ifel(
      taiga_mask, taiga_mass,
      terra::ifel(
        tundra_mask, tundra_mass,
        terra::ifel(
          wetlands_mask, wetland_mass,
          terra::ifel(
            barren_mask, barren_mass,
            NA
          )
        )
      )
    )
    
    layer_mass <- terra::ifel(valid_overlap, layer_mass, 0)
    layer_mass <- terra::mask(layer_mass, land_mask)
    
    layer_mass_list[[d]] <- layer_mass
  }
  
  layer_mass_stack <- rast(layer_mass_list)
  names(layer_mass_stack) <- paste0("depth_", seq_len(n_depths))
  
  total_mass <- app(layer_mass_stack, sum, na.rm = TRUE)
  
  weights <- layer_mass_stack / total_mass
  
  weights <- terra::ifel(
    total_mass > 0,
    weights,
    0
  )
  
  weights <- terra::mask(weights, land_mask)
  names(weights) <- paste0("depth_", seq_len(n_depths))
  
  weights
}
# check: land cells whose land-cover class is in none of the four classes
unclassified <- !(LC %in% c(taiga_classes, tundra_classes, wetlands_classes, barren_classes))
plot(mask(unclassified, land_mask))


# ------------------------------------------------------------------------------
# 8. Moisture modifier xi_theta (Methods)
#    xi_theta = theta / theta_opt              if theta <= theta_opt
#             = (1 - theta) / (1 - theta_opt)  if theta >  theta_opt
# ------------------------------------------------------------------------------
moisture_response <- function(
    theta,
    theta_opt = theta_ref
) {
  
  if (inherits(theta, "SpatRaster")) {
    
    # to ensure meaningful values:
    theta <- terra::clamp(
      theta,
      lower = 0,
      upper = 1,
      values = TRUE
    )
    
    response <- terra::ifel(
      theta <= theta_opt,
      theta / theta_opt,
      (1 - theta) / (1 - theta_opt)
    )
    
    response <- terra::clamp(
      response,
      lower = 0,
      upper = 1,
      values = TRUE
    )
    
  } else {
    
    theta <- pmin(pmax(theta, 0), 1)
    
    response <- ifelse(
      theta <= theta_opt,
      theta / theta_opt,
      (1 - theta) / (1 - theta_opt)
    )
  }
  
  response
}

# mean relative soil moisture over all layers of the input file, and xi_theta;
# constant in time and with depth
theta_present <- terra::app(
  theta,
  mean,
  na.rm = TRUE
)

theta_present <- terra::mask(
  theta_present,
  land_mask
)

xi_theta <- moisture_response(
  theta = theta_present,
  theta_opt = 0.65
)

xi_theta <- terra::mask(
  xi_theta,
  land_mask
)

# land cells without moisture data: xi_theta = 1
xi_theta <- terra::ifel(
  is.na(xi_theta) & land_mask,
  1,
  xi_theta
)

plot(xi_theta)
# check: soil-moisture gaps before and after filling
theta_raw <- rast(theta_file)
theta_raw <- crop(theta_raw, common_extent)

cat("NAs before filling:", global(is.na(theta_raw[[1]]), "sum", na.rm=TRUE)[1,1], "\n")
cat("NAs after filling:", global(is.na(theta[[1]]), "sum", na.rm=TRUE)[1,1], "\n")

# Check specifically over land_mask after the full pipeline
xi_theta_gaps <- is.na(xi_theta) & land_mask
plot(xi_theta_gaps, main = "Remaining xi_theta NAs over land")


# (same function as in section 6, defined again here)
get_temp_layers_from_full <- function(month_index_selected,
                                      temp_idx_months,
                                      n_depths_full,
                                      depth_keep) {
  
  month_index_full <- temp_idx_months[month_index_selected]
  
  ((month_index_full - 1) * n_depths_full) + depth_keep
}


# ------------------------------------------------------------------------------
# 9. Temperature modifier xi_T and monthly mineralisation
# ------------------------------------------------------------------------------

# TRUE:  xi_T from the peaked Arrhenius function (used for all results)
# FALSE: xi_T = 1 in thawed and 0 in frozen layers (test only)

use_temperature_scaling <- TRUE
# Temperature modifier xi_T for every depth layer in one month (Methods):
#   xi_T = g(T) / g(T_ref)  if T > 0 deg C,   0 otherwise (frozen)
compute_xi_T <- function(
    temp_full,
    month_index_selected,
    temp_idx_months,
    n_depths_full,
    depth_keep,
    Ea,
    Ed,
    t_opt_C,
    T_ref_C = 25,
    land_mask,
    use_temperature_scaling = TRUE,
    temp_rate_K = NULL          # fixT: climatological temperature (K) for the RATE only
) {
  
  depth_layers <- get_temp_layers_from_full(
    month_index_selected = month_index_selected,
    temp_idx_months = temp_idx_months,
    n_depths_full = n_depths_full,
    depth_keep = depth_keep
  )
  
  temp_month_depths <- temp_full[[depth_layers]] - 273.15
  
  # No temperature scaling: activity is 1 in thawed soil
  # and 0 in frozen soil.
  if (!use_temperature_scaling) {
    
    xi_T <- terra::ifel(
      is.na(temp_month_depths),
      NA,
      terra::ifel(temp_month_depths > 0, 1, 0)
    )
    
    xi_T <- terra::mask(
      xi_T,
      land_mask
    )
    
    names(xi_T) <- paste0(
      "depth_",
      seq_along(depth_keep)
    )
    
    return(xi_T)
  }
  
  # fixT: the rate uses the climatological temperature (at least 0 deg C). The
  # frozen/thawed gating below always uses the transient temperature, so thaw
  # timing and thaw-season length stay transient in both modes.
  if (is.null(temp_rate_K)) {
    temp_rate_C <- temp_month_depths
  } else {
    temp_rate_C <- terra::clamp(temp_rate_K - 273.15, lower = 0, values = TRUE)
  }
  
  # Temperature response at each grid cell and depth
  g_T <- peaked_arrhenius(
    temp_C = temp_rate_C,
    Ea = Ea,
    Ed = Ed,
    t_opt_C = t_opt_C
  )
  
  # Temperature response under the conditions represented by k_base
  g_T_ref <- peaked_arrhenius(
    temp_C = T_ref_C,
    Ea = Ea,
    Ed = Ed,
    t_opt_C = t_opt_C
  )
  
  # Normalize so that k_T = 1 at 25°C
  xi_T <- g_T / g_T_ref
  
  # No mineralisation in frozen soil
  xi_T <- terra::ifel(
    temp_month_depths > 0,
    xi_T,
    0
  )
  
  xi_T <- terra::ifel(
    is.na(temp_month_depths),
    NA,
    xi_T
  )
  
  xi_T <- terra::clamp(
    xi_T,
    lower = 0,
    upper = Inf,
    values = TRUE
  )
  
  xi_T <- terra::mask(
    xi_T,
    land_mask
  )
  
  names(xi_T) <- paste0(
    "depth_",
    seq_along(depth_keep)
  )
  
  xi_T
}
# One month of mineralisation in every depth layer:
#   N_min = (k_base / 12) * xi_env * N_thaw,org,  and the pool is reduced by N_min.
# The pool can be negative (years with a shallower active layer than in 1850-1900);
# N_min is then negative as well ("signed"), so the bookkeeping stays balanced.
mineralise_depth_pools <- function(
    N_thaw_org,
    xi_env,
    k_base_monthly
) {
  k_depths <- k_base_monthly * xi_env
  
  N_min_depths <- N_thaw_org * k_depths
  
  N_thaw_org <- N_thaw_org - N_min_depths
  
  N_min_month <- terra::app(
    N_min_depths,
    sum,
    na.rm = TRUE
  )
  
  list(
    N_min_month = N_min_month,
    N_thaw_org = N_thaw_org,
    # depth-resolved mineralised N (one layer per depth)
    N_min_depths = N_min_depths
  )
}

# ------------------------------------------------------------------------------
# 8b. fixT: 1850-1900 monthly soil-temperature climatology per depth
#     temp_full is ordered month-major: block b holds the n_depths_full depths of
#     month b. For each calendar month the kept depth layers are averaged over all
#     years of clim_start-clim_end. Result: list of 12 SpatRasters with n_depths
#     layers each (Kelvin), cached on disk for reruns.
# ------------------------------------------------------------------------------

{
  
  cat("Building", clim_start, "-", clim_end, "soil-temperature climatology...\n")
  
  clim_dir <- file.path(out_base, "temp_climatology")   # shared by all models (same soil temperature)
  dir.create(clim_dir, recursive = TRUE, showWarnings = FALSE)
  
  block_years  <- as.integer(format(temp_dates_all, "%Y"))
  block_months <- as.integer(format(temp_dates_all, "%m"))
  
  temp_clim <- vector("list", 12)
  
  for (m in 1:12) {
    clim_file <- file.path(clim_dir, sprintf("temp_clim_%d_%d_ssp%s_month%02d.tif",
                                             clim_start, clim_end, ssp, m))
    
    if (file.exists(clim_file) && !test_mode) {      # no cache in test mode (cropped extent)
      temp_clim[[m]] <- rast(clim_file)
    } else {
      blocks <- which(block_years >= clim_start & block_years <= clim_end & block_months == m)
      if (length(blocks) == 0) stop("No temperature months for the climatology, month ", m)
      
      lyrs <- unlist(lapply(blocks, function(b) (b - 1) * n_depths_full + depth_keep))
      
      tmp_file <- if (test_mode) "" else paste0(clim_file, ".tmp", Sys.getpid(), ".tif")
      temp_clim[[m]] <- terra::tapp(
        temp_full[[lyrs]],
        index    = rep(seq_along(depth_keep), times = length(blocks)),   # one group per depth
        fun      = mean,
        na.rm    = TRUE,
        filename = tmp_file,
        overwrite = TRUE
      )
      if (!test_mode) {                    # rename only when complete: other jobs never read a half-written file
        file.rename(tmp_file, clim_file)
        temp_clim[[m]] <- rast(clim_file)
      }
    }
    names(temp_clim[[m]]) <- paste0("depth_", seq_along(depth_keep))
    cat("  month", m, ": mean of", 
        length(which(block_years >= clim_start & block_years <= clim_end & block_months == m)),
        "years\n")
  }
  
  if (nlyr(temp_clim[[1]]) != n_depths) stop("Climatology has the wrong number of depth layers.")
}


# ------------------------------------------------------------------------------
# 10. Main calculation: thawed N, depth distribution and monthly mineralisation
#     for every year 1850-2099 (see the header for the equations)
# ------------------------------------------------------------------------------

compute_flux_monthly_depth_pools <- function(
    permafrost_total_thawed,
    ALD,
    temp_full,
    temp_month_dates,
    k_base,
    Ea,
    Ed,
    xi_theta,
    T_ref_C,
    start_year = 1850,
    t_opt_C = 28,
    f_inorg = 0.01,
    n_depths,
    depth_bounds,
    params,
    profile_depth_max,
    LC,
    write_yearly_rasters = FALSE,
    use_temperature_scaling = TRUE,
    temp_clim = NULL) {          # fixT: list of 12 rasters (n_depths layers, K); NULL = transient
  
  f_org <- 1 - f_inorg
  n_years <- nlyr(permafrost_total_thawed)
  years <- start_year:(start_year + n_years - 1)
  temp_years <- as.integer(format(temp_month_dates, "%Y"))
  
  # land mask: cells with thawed-N data
  land_mask <- terra::ifel(
    !is.na(permafrost_total_thawed[[nlyr(permafrost_total_thawed)]]),
    1,
    NA
  )
  
  if (nlyr(ALD) != n_years) {
    stop("ALD and permafrost_total_thawed do not have the same number of layers.")
  }
  
  permafrost_total_thawed <- terra::mask(permafrost_total_thawed, land_mask)
  ALD <- terra::mask(ALD, land_mask)
  
  # pre-industrial baseline: mean N_AL over 1850-1900, per grid cell
  baseline_idx <- which(years >= 1850 & years <= 1900)
  baseline_thawed_mean <- terra::mask(
    app(permafrost_total_thawed[[baseline_idx]], mean, na.rm = TRUE),
    land_mask
  )
  
  # lists for the yearly results and the diagnostics
  diagnostic_rows <- list()
  depth_distribution_check_rows <- vector("list", n_years)
  
  organic_pool_yearly_list         <- vector("list", n_years)
  thawed_change_yearly_list        <- vector("list", n_years)
  thawed_permafrost_N_yearly_list  <- vector("list", n_years)
  new_thawed_organic_N_yearly_list <- vector("list", n_years)
  new_thawed_total_N_yearly_list   <- vector("list", n_years)
  N_thaw_inorg_yearly_list <- vector("list", n_years)
  newly_thawed_depth_pg_rows <- vector("list", n_years)
  
  # monthly baseline rate
  k_base_monthly <- k_base / 12
  print("base mineralization")
  print(k_base_monthly)
  
  zero_layer <- terra::mask(permafrost_total_thawed[[1]] * 0, land_mask)
  na_layer   <- zero_layer * NA_real_
  
  # ---- Year 1 (1850): initial organic pool ----
  # The pool starts with the 1850 offset, N_AL(1850) - mean N_AL(1850-1900), distributed
  # over the depth band from the surface to z*(1850)
  first_thawed_total_N <- permafrost_total_thawed[[1]]
  first_baseline_relative_thawed_N <- first_thawed_total_N - baseline_thawed_mean
  previous_baseline_relative_thawed <- first_baseline_relative_thawed_N
  
  preindustrial_ALD <- app(ALD[[baseline_idx]], mean, na.rm = TRUE)
  
  initial_ALD_lower <- ALD[[1]] * 0
  
  initial_depth_weights <- make_depth_weights_ALD_annual_change(
    previous_ALD = initial_ALD_lower,
    current_ALD = ALD[[1]],
    LC = LC,
    depth_bounds = depth_bounds,
    n_depths = n_depths,
    params = params,
    profile_depth_max = profile_depth_max,
    land_mask = land_mask
  )
  
  # normalise the weights; cells without a band (z*(1850) = 0) get weight 0
  layer_sums <- app(initial_depth_weights, sum, na.rm = TRUE)
  # initial_depth_weights <- ifel(layer_sums > 0,
  #                               initial_depth_weights / layer_sums,
  #                               0)                       # <- offset set to 0 where ALD(1850) = 0
  
  # ---- OPTIONAL FIX (switched OFF in this version) ----
  # In cells with z*(1850) = 0 there is no depth band, so the 1850 offset is set to 0 above
  # and does not enter the pool. The lines below distribute it over the band from the surface
  # to the 1850-1900 mean z* instead. To use the fix, replace the normalisation above with:
  #
  pi_weights <- make_depth_weights_ALD_annual_change(
    previous_ALD = initial_ALD_lower, current_ALD = preindustrial_ALD,
    LC = LC, depth_bounds = depth_bounds, n_depths = n_depths, params = params,
    profile_depth_max = profile_depth_max, land_mask = land_mask)
  pi_sums <- app(pi_weights, sum, na.rm = TRUE)
  initial_depth_weights <- ifel(layer_sums > 0, initial_depth_weights / layer_sums,
                                ifel(pi_sums > 0, pi_weights / pi_sums, 0))

  # check: 1850 offset not assigned to any layer (should be ~0 Pg N)
  lost_init <- ifel(app(initial_depth_weights, sum, na.rm = TRUE) == 0,
                    first_baseline_relative_thawed_N * f_org, 0)
  cat("Initial offset not assigned to any layer [Pg N]:",
      global(lost_init * cellSize(lost_init, unit = "m"), "sum", na.rm = TRUE)[1, 1] / 1e12, "\n")

  # initial organic pool per depth layer
  N_thaw_org <-
    (first_baseline_relative_thawed_N * f_org) * initial_depth_weights
  
  names(N_thaw_org) <- paste0("depth_", seq_len(n_depths))
  
  # ---- Yearly loop ----
  for (i in seq_len(n_years)) {
    yr <- years[i]
    cat("Processing year", yr, "(", i, "of", n_years, ")\n")
    
    # monthly results of this year
    N_min_year_list  <- vector("list", 12)
    N_inorg_year_list <- vector("list", 12)
    xi_T_year_list          <- vector("list", 12)
    xi_env_year_list   <- vector("list", 12)
    N_min_depths_year_list <- vector("list", 12)   # depth-resolved, n_depths layers per month
    
    # (a) thawed N relative to the baseline (N_thaw,cum) and its annual change (N_thaw)
    current_thawed <- permafrost_total_thawed[[i]]
    current_baseline_relative_thawed <- current_thawed - baseline_thawed_mean
    current_ALD <- ALD[[i]]
    
    thawed_permafrost_N_yearly_list[[i]] <- current_baseline_relative_thawed
    
    # year 1: the 1850 offset is already in the initial pool (see above); its depth band in
    # the loop has zero width (previous_ALD = current_ALD), so it is not added a second time
    if (i == 1L) {
      new_thawed_total_N     <- current_baseline_relative_thawed
      new_thawed_organic_N   <- current_baseline_relative_thawed * f_org
      thawed_N_annual_change <- current_baseline_relative_thawed
      previous_ALD = ALD[[1]]
    }
    else {
      thawed_N_annual_change <- current_baseline_relative_thawed - previous_baseline_relative_thawed
      new_thawed_total_N     <- thawed_N_annual_change 
      new_thawed_organic_N   <- new_thawed_total_N * f_org
    }
    
    # (b) distribute the newly thawed organic N over the depth layers:
    #     weights from the N profile in the band between last year's and this year's z*
    NContentLayer_year <- make_depth_weights_ALD_annual_change(
      previous_ALD = previous_ALD,
      current_ALD = current_ALD,
      LC = LC,
      depth_bounds = depth_bounds,
      n_depths = n_depths,
      params = params,
      profile_depth_max = profile_depth_max,
      land_mask = land_mask
    )
    
    layer_sums <- terra::app(NContentLayer_year, sum, na.rm = TRUE)
    NContentLayer_year <- terra::ifel(layer_sums > 0, NContentLayer_year / layer_sums, 0)
    
    
    # Fallback: N change but no z* band (e.g. z* at the 5 m cap in both years)
    # -> put all of it into the layer that contains z*
    no_band <- (layer_sums <= 0) & (abs(new_thawed_organic_N) > 0)
    
    # not in year 1: the 1850 N is already in the initial pool
    if (i > 1 && isTRUE(terra::global(no_band, "max", na.rm = TRUE)[1, 1] > 0)) {
      z_cap   <- terra::clamp(current_ALD, lower = 0, upper = profile_depth_max, values = TRUE)
      # layer index d such that depth_bounds[d] < z* <= depth_bounds[d+1]; z* = 0 -> layer 1
      z_layer <- terra::app(z_cap, function(z)
        pmax(1, findInterval(z, depth_bounds, left.open = TRUE, rightmost.closed = TRUE)))
      
      for (d in seq_len(n_depths)) {
        NContentLayer_year[[d]] <- terra::ifel(no_band, terra::ifel(z_layer == d, 1, 0),
                                               NContentLayer_year[[d]])
      }
      cat("  fallback z* layer used in",
          terra::global(no_band, "sum", na.rm = TRUE)[1, 1], "cells\n")
    }
    
    new_thawed_total_N_yearly_list[[i]]   <- new_thawed_total_N
    new_thawed_organic_N_yearly_list[[i]] <- new_thawed_organic_N
    
    newly_thawed_org_depths <- new_thawed_organic_N * NContentLayer_year
    
    # (c) check: organic N before and after the depth distribution (should be equal)
    distributed_organic_N_sum <- terra::app(newly_thawed_org_depths, sum, na.rm = TRUE)
    distribution_difference    <- distributed_organic_N_sum - new_thawed_organic_N
    distribution_abs_difference <- abs(distribution_difference)
    
    distribution_relative_difference <- terra::ifel(
      abs(new_thawed_organic_N) > 1e-12,
      distribution_difference / new_thawed_organic_N,
      NA
    )
    
    distribution_area_rast <- terra::cellSize(new_thawed_organic_N, unit = "m")
    
    organic_before_distribution_pg <- terra::global(new_thawed_organic_N * distribution_area_rast, "sum", na.rm = TRUE)[1, 1] / 1e12
    organic_after_distribution_pg  <- terra::global(distributed_organic_N_sum * distribution_area_rast, "sum", na.rm = TRUE)[1, 1] / 1e12
    organic_distribution_difference_pg <- organic_after_distribution_pg - organic_before_distribution_pg
    
    organic_distribution_relative_error <- if (abs(organic_before_distribution_pg) > 1e-15) {
      organic_distribution_difference_pg / organic_before_distribution_pg
    } else {
      NA_real_
    }
    
    weight_sum_check <- terra::app(NContentLayer_year, sum, na.rm = TRUE)
    weight_sum_on_input <- terra::mask(weight_sum_check, abs(new_thawed_organic_N) > 1e-12)
    weight_sum_range <- terra::global(weight_sum_on_input, "range", na.rm = TRUE)
    
    depth_distribution_check_rows[[i]] <- data.frame(
      Year = yr,
      organic_before_distribution_pg = organic_before_distribution_pg,
      organic_after_distribution_pg  = organic_after_distribution_pg,
      difference_pg                  = organic_distribution_difference_pg,
      relative_error                 = organic_distribution_relative_error,
      mean_abs_cell_difference_kg_m2 = terra::global(distribution_abs_difference, "mean", na.rm = TRUE)[1, 1]
      
    )
    
    
    
    # newly thawed organic N per depth layer, pan-Arctic (Pg N)
    newly_thawed_depth_pg_year <- terra::global(
      newly_thawed_org_depths * distribution_area_rast,
      "sum",
      na.rm = TRUE
    )[, 1] / 1e12
    
    newly_thawed_depth_pg_rows[[i]] <- data.frame(
      Year = yr,
      depth_index = seq_len(n_depths),
      depth_mid_m = depth_vals,
      depth_thickness_m = depth_thickness,
      newly_thawed_organic_N_pg = newly_thawed_depth_pg_year
    )
    
    # (d) add the newly thawed organic N to the pool; pre-thaw inorganic N = f_inorg * N_thaw
    N_thaw_org <- N_thaw_org + newly_thawed_org_depths
    N_thaw_inorg_year  <- new_thawed_total_N * f_inorg
    N_thaw_inorg_yearly_list[[i]] <- N_thaw_inorg_year
    
    # (e) monthly mineralisation; xi_theta is constant in time
    xi_theta <- xi_theta   # (no effect; kept so the code is unchanged)
    
    month_idx_year <- which(temp_years == yr)
    if (length(month_idx_year) == 0) {
      stop(paste("No temperature months found for year", yr))
    }
    
    month_counter <- 1
    
    # ---- Monthly loop ----
    for (j in month_idx_year) {
      month_number <- as.integer(format(temp_month_dates[j], "%m"))
      
      # xi_T per depth layer
      xi_T <- compute_xi_T(
        temp_full = temp_full,
        month_index_selected = j,
        temp_idx_months = temp_idx_months,
        n_depths_full = n_depths_full,
        depth_keep = depth_keep,
        Ea = Ea,
        Ed = Ed,
        t_opt_C = t_opt_C,
        T_ref_C = T_ref_C,
        land_mask = land_mask,
        use_temperature_scaling = use_temperature_scaling,
        temp_rate_K = if (is.null(temp_clim)) NULL else temp_clim[[month_number]]   # fixT
      )
      
      # diagnostics: thickness-weighted mean of xi_T, and xi_T weighted by the organic pool
      xi_T_depth_mean   <- weighted_depth_mean(xi_T, depth_weights)
      organic_pool_abs     <- abs(N_thaw_org)
      organic_pool_abs_sum <- terra::app(organic_pool_abs, sum, na.rm = TRUE)
      
      xi_T_pool_weighted <- terra::app(xi_T * organic_pool_abs, sum, na.rm = TRUE) / organic_pool_abs_sum
      xi_T_pool_weighted <- terra::ifel(organic_pool_abs_sum > 0, xi_T_pool_weighted, NA)
      
      # xi_env = xi_T * xi_theta per layer
      xi_env <- xi_T * xi_theta
      xi_env <- terra::clamp(
        xi_env,
        lower = 0,
        upper = Inf,
        values = TRUE
      )
      
      # Unknown k (missing temperature or moisture) -> no mineralisation, but keep the pool
      xi_env <- terra::ifel(is.na(xi_env), 0, xi_env)
      xi_env <- terra::mask(xi_env, land_mask)
      
      xi_env_pool_weighted <- terra::app(xi_env * organic_pool_abs, sum, na.rm = TRUE) / organic_pool_abs_sum
      xi_env_pool_weighted <- terra::ifel(organic_pool_abs_sum > 0, xi_env_pool_weighted, NA)
      
      xi_env_depth_mean <- weighted_depth_mean(xi_env, depth_weights)
      
      # mineralise every layer of the pool
      mineralisation_result  <- mineralise_depth_pools(
        N_thaw_org = N_thaw_org,
        xi_env = xi_env,
        k_base_monthly = k_base_monthly
      )
      
      N_min_month <- mineralisation_result$N_min_month
      N_thaw_org    <- mineralisation_result$N_thaw_org
      N_min_depths_month <- mineralisation_result$N_min_depths
      
      # pre-thaw inorganic N is released evenly over June-August
      N_thaw_inorg_month <- if (month_number %in% 6:8) N_thaw_inorg_year / 3 else zero_layer
      N_inorg_month <- N_min_month + N_thaw_inorg_month
      
      area_rast <- terra::cellSize(xi_T_depth_mean, unit = "m")
      # ------------------------------------------------------------------
      # Collapse xi_env across depth BEFORE calling global() on it.
      # Without this, global() returns one row per depth layer, and [1,1]
      # silently grabs only the shallowest layer (depth_1 ~ 0.01 m) instead
      # of a genuine depth-unweighted mean.
      # ------------------------------------------------------------------
      xi_env_depth_unweighted <- terra::app(xi_env, mean, na.rm = TRUE)
      
      # monthly pan-Arctic diagnostics: N fluxes in Pg N, modifiers as area-weighted means
      diagnostic_rows[[length(diagnostic_rows) + 1]] <- data.frame(
        Date = temp_month_dates[j],
        Year = yr,
        Month = month_number,
        N_min_pg_monthly   = terra::global(N_min_month * area_rast, "sum", na.rm = TRUE)[1, 1] / 1e12,
        N_inorg_pg_monthly   = terra::global(N_inorg_month * area_rast, "sum", na.rm = TRUE)[1, 1] / 1e12,
        N_thaw_inorg_pg_monthly    = terra::global(N_thaw_inorg_month * area_rast, "sum", na.rm = TRUE)[1, 1] / 1e12,
        xi_T_mean_monthly         = terra::global(xi_T_depth_mean, "mean", weights = area_rast, na.rm = TRUE)[1, 1],
        xi_theta_mean_monthly  = terra::global(xi_theta, "mean", weights = area_rast, na.rm = TRUE)[1, 1],
        xi_env_pool_weighted_mean = terra::global(xi_env_pool_weighted, "mean", weights = area_rast, na.rm = TRUE)[1, 1],
        xi_T_pool_weighted_mean   = terra::global(xi_T_pool_weighted, "mean", weights = area_rast, na.rm = TRUE)[1, 1],
        xi_env_depth_unweighted_mean = terra::global(xi_env_depth_unweighted, "mean", weights = area_rast, na.rm = TRUE)[1, 1]
      )
      
      N_min_year_list[[month_counter]]  <- N_min_month
      N_inorg_year_list[[month_counter]] <- N_inorg_month
      xi_T_year_list[[month_counter]]          <- xi_T_depth_mean
      xi_env_year_list[[month_counter]]   <- weighted_depth_mean(xi_env, depth_weights)
      N_min_depths_year_list[[month_counter]] <- N_min_depths_month
      
      month_counter <- month_counter + 1
    }
    
    # (f) write the monthly maps of this year (one NetCDF per variable and year)
    if (write_yearly_rasters) {
      write_nc_layer <- function(layer_list, name_suffix) {
        r_stack <- rast(layer_list)
        terra::time(r_stack) <- seq(as.Date(paste0(yr, "-01-16")), by = "month", length.out = 12)
        names(r_stack) <- month.abb
        terra::writeRaster(
          r_stack,
          file.path(out_dir_yearly, paste0("arctic_", name_suffix, "_", ssp, "_", yr, ".nc")),
          overwrite = TRUE,
          filetype = "NetCDF"
        )
      }
      write_nc_layer(N_min_year_list,  "mineralised_N_monthly_w_temp_sm")
      write_nc_layer(N_inorg_year_list, "total_inorg_N_monthly_w_temp_sm")
      write_nc_layer(xi_T_year_list,          "k_T_temperature_only_monthly")
      write_nc_layer(xi_env_year_list,   "k_env_monthly_w_temp_sm")
    }
    # (g) end-of-year state; the current year becomes the previous year
    organic_pool_remaining <- app(N_thaw_org, sum, na.rm = TRUE)
    N_min_year   <- app(rast(N_min_year_list), sum, na.rm = TRUE)
    N_inorg_year <- app(rast(N_inorg_year_list), sum, na.rm = TRUE)
    previous_baseline_relative_thawed <- current_baseline_relative_thawed
    previous_ALD = ALD[[i]]
    
    organic_pool_yearly_list[[i]]             <- organic_pool_remaining
    thawed_change_yearly_list[[i]]            <- thawed_N_annual_change
    gc()
  }
  
  # return the results of all years
  list(
    diagnostic_df                  = dplyr::bind_rows(diagnostic_rows),
    depth_distribution_check_df   = dplyr::bind_rows(depth_distribution_check_rows),
    thawed_permafrost_N_yearly    = rast(thawed_permafrost_N_yearly_list),
    organic_pool_remaining_yearly = rast(organic_pool_yearly_list),
    thawed_change_yearly          = rast(thawed_change_yearly_list),
    new_thawed_organic_N_yearly   = rast(new_thawed_organic_N_yearly_list),
    new_thawed_total_N_yearly     = rast(new_thawed_total_N_yearly_list),
    N_thaw_inorg_yearly= rast(N_thaw_inorg_yearly_list),
    newly_thawed_depth_pg_df = dplyr::bind_rows(newly_thawed_depth_pg_rows) 
  )
  
}


# ---- Run the simulation ----
flux_result <- compute_flux_monthly_depth_pools(
  permafrost_total_thawed = thawed_total,
  ALD = ALD,
  temp_full = temp_full,
  temp_month_dates = temp_month_dates,
  k_base = k_base,
  Ea = Ea_nitrification,
  Ed = Ed_nitrification,
  xi_theta = xi_theta,
  T_ref_C = T_ref_C,
  start_year = start_year,
  t_opt_C = t_opt_C,
  f_inorg = f_inorg,
  n_depths = n_depths,
  depth_bounds = depth_bounds,
  params = params,
  profile_depth_max = profile_depth_max,
  LC = LC,
  write_yearly_rasters = write_yearly_rasters,
  use_temperature_scaling = use_temperature_scaling,
  temp_clim = temp_clim
)

# ------------------------------------------------------------------------------
# 11. Extract the outputs and write the depth-distribution tables
# ------------------------------------------------------------------------------
diagnostic_df <- flux_result$diagnostic_df
# yearly maps of the main quantities, with years as layer names and time axis
thawed_permafrost_N <- prepare_yearly_raster(
  flux_result$thawed_permafrost_N_yearly,
  start_year = start_year
)

new_thawed_organic_N <- prepare_yearly_raster(
  flux_result$new_thawed_organic_N_yearly,
  start_year = start_year
)

new_thawed_total_N <- prepare_yearly_raster(
  flux_result$new_thawed_total_N_yearly,
  start_year = start_year
)

organic_pool_remaining <- prepare_yearly_raster(
  flux_result$organic_pool_remaining_yearly,
  start_year = start_year
)

thawed_N_annual_change <- prepare_yearly_raster(
  flux_result$thawed_change_yearly,
  start_year = start_year
)

N_thaw_inorg_yearly <- prepare_yearly_raster(
  flux_result$N_thaw_inorg_yearly,
  start_year = start_year
)


# check of the depth distribution (section 10 c), one row per year
depth_distribution_check_df <-
  flux_result$depth_distribution_check_df

print(depth_distribution_check_df)

write.csv(
  depth_distribution_check_df,
  file.path(
    out_dir,
    paste0(
      "depth_distribution_conservation_check_",
      ssp,
      "_1850_2099.csv"
    )
  ),
  row.names = FALSE
)


# newly thawed organic N per depth layer and year
newly_thawed_depth_org_df <-
  flux_result$newly_thawed_depth_pg_df

print(newly_thawed_depth_org_df)

write.csv(
  newly_thawed_depth_org_df,
  file.path(
    out_dir,
    paste0(
      "depth_distribution_organic_pool_",
      ssp,
      "_1850_2099.csv"
    )
  ),
  row.names = FALSE
)

# ============================================================
# ------------------------------------------------------------------------------
# 12. Monthly diagnostics table (main input of the analysis scripts)
#     + yearly organic pool and annual change in thawed N (Pg N)
# ------------------------------------------------------------------------------

cat("Diagnostics...\n")

area_rast <- cellSize(organic_pool_remaining[[1]], unit = "m")

organic_pool_pg_yearly <- global(
  organic_pool_remaining * area_rast,
  "sum",
  na.rm = TRUE
)[, 1] / 1e12

thawed_change_pg_yearly <- global(
  thawed_N_annual_change * area_rast,
  "sum",
  na.rm = TRUE
)[, 1] / 1e12

yearly_extra_df <- data.frame(
  Year = as.integer(format(time(organic_pool_remaining), "%Y")),
  N_thaw_org_pg = organic_pool_pg_yearly,
  N_thaw_pg = thawed_change_pg_yearly
)

diagnostic_df <- diagnostic_df %>%
  left_join(yearly_extra_df, by = "Year")

print(head(diagnostic_df))
print(summary(diagnostic_df))

write.csv(
  diagnostic_df,
  file.path(out_dir, paste0("arctic_monthly_diagnostics_w_temp", ssp, "_1850_2100.csv")),
  row.names = FALSE
)

# check: mean modifiers 2000-2014

present_xi_summary <- diagnostic_df %>%
  filter(Year >= 2000, Year <= 2014) %>%
  summarise(
    mean_xi_T        = mean(xi_T_mean_monthly, na.rm = TRUE),
    mean_xi_theta = mean(xi_theta_mean_monthly, na.rm = TRUE),
    mean_xi_env      = mean(xi_env_depth_unweighted_mean, na.rm = TRUE)
  )

print(present_xi_summary)


# ------------------------------------------------------------------------------
# 13. Write the yearly maps (NetCDF, kg N m-2)
# ------------------------------------------------------------------------------

cat("Writing outputs...\n")

out_dir_yearly <- file.path(out_dir, paste0("yearly_nc_", ssp))
dir.create(out_dir_yearly, recursive = TRUE, showWarnings = FALSE)

years <- 1850:2099

writeRaster(
  thawed_permafrost_N,
  file.path(
    out_dir,
    paste0(
      "arctic_permafrost_thawed_total_N_",
      ssp,
      "_", run, "_1850_2099_w_temp.nc"
    )
  ),
  overwrite = TRUE,
  filetype = "NetCDF",
  datatype = "FLT4S",
  gdal = c("FORMAT=NC4", "COMPRESS=DEFLATE", "ZLEVEL=6")
)

writeRaster(
  new_thawed_organic_N,
  file.path(
    out_dir,
    paste0(
      "arctic_new_thawed_organic_N_yearly_",
      ssp,
      "_", run, "_1850_2099_w_temp.nc"
    )
  ),
  overwrite = TRUE,
  filetype = "NetCDF",
  datatype = "FLT4S",
  gdal = c("FORMAT=NC4", "COMPRESS=DEFLATE", "ZLEVEL=6")
)


writeRaster(
  new_thawed_total_N,
  file.path(
    out_dir,
    paste0(
      "arctic_new_thawed_total_N_yearly_",
      ssp,
      "_", run, "_1850_2099_w_temp.nc"
    )
  ),
  overwrite = TRUE,
  filetype = "NetCDF",
  datatype = "FLT4S",
  gdal = c("FORMAT=NC4", "COMPRESS=DEFLATE", "ZLEVEL=6")
)

writeRaster(
  organic_pool_remaining,
  file.path(
    out_dir,
    paste0(
      "arctic_organic_N_pool_remaining_yearly_",
      ssp,
      "_", run, "_1850_2099_w_temp.nc"
    )
  ),
  overwrite = TRUE,
  filetype = "NetCDF",
  datatype = "FLT4S",
  gdal = c("FORMAT=NC4", "COMPRESS=DEFLATE", "ZLEVEL=6"))
writeRaster(
  N_thaw_inorg_yearly,
  file.path(
    out_dir,
    paste0(
      "arctic_pre_thaw_inorg_N_yearly_",
      ssp,
      "_", run, "_1850_2099_w_temp.nc"
    )
  ),
  overwrite = TRUE,
  filetype = "NetCDF",
  datatype = "FLT4S",
  gdal = c("FORMAT=NC4", "COMPRESS=DEFLATE", "ZLEVEL=6")
)


cat("Finished writing raster outputs.\n")
cat("Finished SSP", ssp, "\n")
cat("Log file:", log_file, "\n")