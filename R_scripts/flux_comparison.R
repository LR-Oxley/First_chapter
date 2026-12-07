# ============================================================
# flux_comparison.R
#
# Arctic N fluxes: pan-Arctic and by biome
#
# Compares three N inputs to Arctic soils:
#   - N_inorg: inorganic N mobilised by permafrost thaw, N_thaw,inorg + N_min
#              (4D_min_models.R, monthly NetCDF files)
#   - N fixation      (CMIP6, kg N m-2 s-1)
#   - N deposition    (CMIP6, kg N m-2 s-1)
#
# for present day (1995-2014) and the end of the century (2080-2099,
# absolute values), pan-Arctic and split into four biomes
# (Taiga, Tundra, Wetlands, Barren).
#
# Uncertainty (reported as mean [min, max]; SD kept in the tables)
#   thaw N:               one mineralisation run per CMIP6 model; every
#                         quantity is computed per model, then multi-model
#                         mean [min, max] across models
#   fixation, deposition: one dataset (NorESM2-MM fixation, CMIP6 deposition
#                         forcing). Present day = mean of CMIP6 and observations,
#                         range = [lower, higher] of the two estimates; 2080-2099 =
#                         present day + model change, range shifted by the same change
#
# Present-day fixation and deposition = mean of observations and CMIP6
# (setting pool_obs_present). Changes to 2080-2099 are always computed on the
# same baseline as for thaw N: model future minus model present day. The
# 2080-2099 values shown are the present-day value plus this model change
# (setting future_method = "add_change"), so the difference between the
# present-day and future bars equals the model change.
#
# Outputs: tables in analysis/flux_comparison, figures in graphs/
#   (main text: N_flux_comparison_by_biome_Tg_yr; supplement: N_flux_comparison_by_biome_g_m2_yr;
#    all others in graphs/additional_graphs/flux_comparison)
#   Figure 1: pan-Arctic comparison          N_flux_comparison_pan_arctic_<unit>.png/.pdf
#   Figure 2: comparison split by biome, two versions (choose in Step 1):
#     "contribution": biome contribution to the pan-Arctic flux
#                                            N_flux_comparison_by_biome_<unit>.png/.pdf
#     "intensity":    biome flux per unit area relative to the pan-Arctic
#                     mean (1 = average; >1 = more per m2 than its area
#                     share would suggest)   N_flux_comparison_by_biome_intensity.png/.pdf
#   Tables:   annual values, present-day, anomalies, biome shares,
#             relative contributions (.csv)
#   Supplementary Tables S7 (Tg N yr-1) and S8 (g N m-2 yr-1), as in the manuscript:
#             table_supplementary_S7_N_inputs_Tg_yr.csv, table_supplementary_S8_N_inputs_g_m2_yr.csv,
#             table_supplementary_S7_S8_values.csv (the same as numbers: value, lo, hi)
#
# The script runs top to bottom in 13 steps. Change settings in Step 1 only.
#
# Loading the yearly NetCDF files (Steps 4-5) is slow. The resulting tables
# are cached in <out_dir>/cache/ (one .rds per SSP x model run), so later
# runs skip the loading.
#   Rscript flux_comparison.R load         -> only fill the cache (e.g. as a
#                                             SLURM job), then stop
#   source() / Rscript without "load"      -> use the cache, make all tables
#                                             and figures
# The cache file names contain the name of the run folder (thaw_base), so
# runs from another folder are not mixed up with old cached tables.
#
# Run after 4D_min_models.R (SSP1-2.6, SSP3-7.0, SSP5-8.5, all models).
# Plotting style (SSP colours): R_scripts/plot_style.R
# ============================================================


# ------------------------------------------------------------
# Step 0: packages
# ------------------------------------------------------------
library(terra)
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(patchwork)   # stacks the two panels of Figure 2; install.packages("patchwork")
source("R_scripts/config.R")
source("R_scripts/plot_style.R")       # ssp_colors


# ------------------------------------------------------------
# Step 1: settings
# ------------------------------------------------------------

# folders
out_dir   <- analysis_folder("flux_comparison")    # tables (and the cache): analysis/flux_comparison
extra_dir <- extra_fig_folder("flux_comparison")   # additional figures
# folder of each Figure 2 version (file-name tag): main text, supplement, or additional
fig2_dir <- function(tag) switch(tag, Tg_yr = fig_main_dir, g_m2_yr = fig_supp_dir, extra_dir)

# cache for the loaded tables (Steps 4-5)
cache_dir     <- file.path(out_dir, "cache")
rebuild_cache <- FALSE   # TRUE = ignore the cache and read all NetCDF files again
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

# "load" as command-line argument: only fill the cache, no tables or figures
load_only <- "load" %in% commandArgs(trailingOnly = TRUE)

# study region (60-90 N)
ext_sub <- ext(-179.95, 179.95, 60, 90)

# scenarios (no CMIP6 fixation / deposition for SSP2-4.5)
ssps        <- c("126", "370", "585")
ssp_labels  <- c("126" = "SSP1-2.6", "370" = "SSP3-7.0", "585" = "SSP5-8.5")
ssp_colours <- ssp_colors[unname(ssp_labels)]         # from plot_style.R

# periods
baseline_start <- 1995   # present day: last 20 years of the historical run
baseline_end   <- 2014
future_start   <- 2080
future_end     <- 2099
years_needed   <- c(baseline_start:baseline_end, future_start:future_end)

# flux names (order = bottom to top on the y axis)
N_inorg_name <- "Total inorg. due to permafrost thaw"
fix_name <- "N Fixation"
dep_name <- "N Deposition"
variable_order <- c(N_inorg_name, fix_name, dep_name)

# axis labels for the fluxes (symbols as in the Methods)
variable_labels <- function(v) {
  as.expression(lapply(as.character(v), function(x) switch(x,
                                                           "Total inorg. due to permafrost thaw" = quote(N[inorg]),
                                                           "N Fixation"   = "N fixation",
                                                           "N Deposition" = "N deposition",
                                                           x)))
}

# thaw-N input (part of the NetCDF file name): "total_inorg_N" = N_inorg, "mineralised_N" = N_min
thaw_flux_var <- "total_inorg_N"

# mineralisation runs: one per CMIP6 model, <min_base>/<model>_2perc_baseline/yearly_nc_<ssp>/
thaw_base <- main_runs_dir   # as base_dir in analysis_csv_models.R
models_per_ssp <- list(
  "126" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "370" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM"),
  "585" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM")
)
model_labels <- c(Nor = "NorESM2-LM", MRI = "MRI-ESM2-0", MIROC6 = "MIROC6",
                  FGOALS = "FGOALS-f3-L", E3SM = "E3SM-1-0")
# TRUE: stop if any SSP x model run is missing (so the ensemble is complete)
require_complete <- TRUE

# SD across models: population SD (divisor n), as in the methods
sd_models <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 2) return(NA_real_)
  sqrt(sum((x - mean(x))^2) / n)
}

# ---- Reporting: multi-model mean [min, max] across models ----
# all numbers for the text are given as mean [range of the individual models]
fmt_range <- function(x, digits = 2, unit = "") {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_character_)
  f <- paste0("%.", digits, "f")
  s <- if (length(x) < 2) sprintf(f, mean(x)) else
    sprintf(paste0(f, " [", f, ", ", f, "]"), mean(x), min(x), max(x))
  if (nzchar(unit)) paste(s, unit) else s
}
min_models <- function(x) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else min(x) }
max_models <- function(x) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else max(x) }
fmt_lohi <- function(m, lo, hi, digits = 2) {          # vectorised: mean [lo, hi] from columns
  f <- paste0("%.", digits, "f")
  ifelse(is.na(lo) | is.na(hi), sprintf(f, m),
         sprintf(paste0(f, " [", f, ", ", f, "]"), m, lo, hi))
}

# NetCDF file name written by 4D_min_models.R: variable, SSP, year
thaw_file_fmt <- "arctic_%s_monthly_w_temp_sm_%s_%d.nc"

# deposition and fixation files (%s = SSP code)
dep_file_fmt <- "input_data/dep_1850_2100_ssp%s_totalN.nc"
fix_file_fmt <- "input_data/fix_1850_2100_ssp%s.nc"
seconds_per_year <- 31556926

# land mask (model domain) and land cover
# any thaw-script output works: all models share the same land mask
thawed_file <- file.path(thaw_data_dir, "arctic_total_thawed_370_60N_Nor.nc")

lc_file     <- "input_data/LC_60deg.nc"

# land-cover classes per biome; all other codes (water, NA, ...) are EXCLUDED
biome_classes <- list(
  Taiga    = c(1, 2, 3, 4, 5, 8, 9),
  Tundra   = c(6, 7, 10, 12, 14),
  Wetlands = 11,
  Barren   = c(13, 15, 16)
)
biome_levels  <- names(biome_classes)
biome_colours <- c(Taiga = "#1B7839", Tundra = "#7FBC41",
                   Wetlands = "#2166AC", Barren = "#BF812D")

# observations for present day (pan-Arctic only), g N m-2 yr-1
obs <- tibble(
  Variable = c(fix_name, dep_name),
  obs_mean = c(0.490, 0.140),    
  obs_sd   = c(0.440, 0.110)
)

# TRUE = present-day N fixation and deposition = mean of observations and
#        CMIP6 (in both figures and all tables); the biome split follows the
#        CMIP6 pattern. Future anomalies stay CMIP6-only (future minus CMIP6
#        present day). FALSE = CMIP6 only.
pool_obs_present <- TRUE

# 2080-2099 fixation and deposition (only relevant if pool_obs_present = TRUE):
#   "add_change" = present-day value (observations + CMIP6) + model change
#                  (model 2080-2099 minus model 1995-2014); the change is the
#                  same as in the model, i.e. the same baseline as for thaw N
#   "scale"      = CMIP6 2080-2099 scaled by the present-day factor
#                  (changes the size of the increase by that factor)
#   "model"      = CMIP6 2080-2099 unchanged
future_method <- "add_change"

# figures
fig_width_cm  <- 15
fig_height_cm <- 10
fig_dpi       <- 500
base_pt  <- 7       # axis titles, panel titles
axis_pt  <- 6       # tick labels, legend
label_pt <- 5       # numbers next to bars in Figure 1
biome_label_pt   <- 4      # numbers next to bars in Figure 2
label_biome_bars <- FALSE  # TRUE = also write values next to the biome bars in Figure 2
label_total_bars <- FALSE  # TRUE = write values next to the pan-Arctic / SSP bars in Figure 2
fig2_biomes      <- c("Taiga", "Tundra", "Wetlands")   # biomes shown in Figure 2 (Barren ~0, left out);
# pan-Arctic bars still include all biomes
group_gap_rows   <- 0.5     # new: space between SSP groups
bar_alpha_total  <- 0.7    # transparency of the pan-Arctic / SSP bars in Figure 2 (0-1)
bar_alpha_biome  <- 0.7    # transparency of the biome bars in Figure 2 (0-1)
bar_width_total <- 0.95    # pan-Arctic / SSP bars in Figure 2 (1 = touching the next row)
bar_width_biome <- 0.45    # biome bars in Figure 2
band_fill        <- "grey91"   # background band behind every other flux (grey-white-grey)
band_extend_cm   <- NULL       # how far bands reach left of the panel, under the y labels;
x_axis_lwd <- 0.6     # thickness of the x-axis line (mm); try 0.4-0.8
errorbar_type <- "range"   # error bars in Figures 1 and 2: "range" = [min, max] (as in the text), "sd" = +/- SD
fig2_n_xbreaks <- 15       # approximate number of x-axis ticks in Figure 2 (ggplot default ~5)
fig2_minor_x   <- TRUE     # TRUE = minor grid lines between the x ticks
# NULL = width of the longest flux name + 0.2 cm

# Figure 2 versions to draw (one or both):
#   "contribution" = biome contribution to the pan-Arctic flux (bars add up
#                    to the pan-Arctic bar); drawn once per unit
#   "intensity"    = biome flux per m2 / pan-Arctic flux per m2
#                    (= share of flux / share of area); unit-free, drawn once
fig2_modes <- c("contribution", "intensity")

# intensity is left empty (n/a) when the pan-Arctic flux or change is
# smaller than this (g N m-2 yr-1): dividing by ~0 gives meaningless ratios
min_abs_for_ratio <- 0.02

units <- c("g_m2_yr", "Tg_yr")
unit_axis_labels <- list(
  g_m2_yr = expression("N (g N m"^{-2} * " yr"^{-1} * ")"),
  Tg_yr   = expression("N (Tg N yr"^{-1} * ")")
)
intensity_axis_label <- "Flux per unit area relative to the pan-Arctic mean (pan-Arctic = 1)"

# panel labels (a), (b) in both figures (AGU: lowercase letters, no Roman numerals)
panel_lab <- c("Present day" = "(a) Present day (1995-2014)", "2080-2099" = "(b) End of century (2080-2099)")


# ------------------------------------------------------------
# Step 2: study domain and biome map
#
# biome_r: raster with value 1-4 (= position in biome_levels) in every cell
#          of the study domain, NA everywhere else.
# ------------------------------------------------------------

# 2a. model land mask
thawed    <- crop(rast(thawed_file), ext_sub)
model_land <- !is.na(thawed[[nlyr(thawed)]])          # TRUE on model land cells

# 2b. land cover on the same grid
LC <- crop(rast(lc_file)[[1]], ext_sub)
LC <- resample(LC, thawed[[1]], method = "near")

# 2c. reclassification table: land-cover code -> biome number
#     (one row per code, e.g. code 11 -> 3 = Wetlands)
rcl <- NULL
for (i in seq_along(biome_classes)) {
  rcl <- rbind(rcl, cbind(biome_classes[[i]], i))
}

# 2d. biome map; codes not in the table become NA (= excluded)
biome_r <- classify(round(LC), rcl, others = NA)
biome_r <- mask(biome_r, model_land, maskvalues = 0)
names(biome_r) <- "zone"

# 2e. areas
cell_area   <- cellSize(thawed[[1]], unit = "m")
area_model  <- global(mask(cell_area, model_land, maskvalues = 0), "sum", na.rm = TRUE)[1, 1]
area_domain <- global(mask(cell_area, biome_r), "sum", na.rm = TRUE)[1, 1]

cat("Model land area      [10^6 km2]:", round(area_model / 1e12, 3), "\n")
cat("Study domain (biomes)[10^6 km2]:", round(area_domain / 1e12, 3), "\n")
cat("Excluded (no biome)  [10^6 km2]:", round((area_model - area_domain) / 1e12, 3),
    sprintf("(%.2f %%)", 100 * (area_model - area_domain) / area_model), "\n")

biome_area <- zonal(cell_area, biome_r, "sum", na.rm = TRUE)
biome_area$Biome <- biome_levels[biome_area$zone]
biome_area$area_Mkm2 <- biome_area$area / 1e12
print(biome_area[, c("Biome", "area_Mkm2")])


# ------------------------------------------------------------
# Step 3: helper -- sum a stack of annual flux maps per biome
#
# Input:  r_gm2  = raster, one layer per year, in g N m-2 yr-1
#         years  = the year of each layer
# Output: table with one row per biome and year, plus "Pan-Arctic":
#         Biome, Year, g_N_yr (total mass per year), area_m2 (area with data)
# ------------------------------------------------------------
biome_totals <- function(r_gm2, years) {
  
  names(r_gm2) <- paste0("y", years)
  
  # biome map on the grid of this raster (only resampled if grids differ)
  zones <- biome_r
  if (!compareGeom(r_gm2, biome_r, stopOnError = FALSE)) {
    zones <- resample(biome_r, r_gm2, method = "near")
  }
  area <- cellSize(r_gm2[[1]], unit = "m")
  
  # mass per cell = flux x cell area; area counted only where there is data
  mass_per_cell <- r_gm2 * area
  area_with_data <- (!is.na(r_gm2)) * area
  
  # sum per biome (one column per year) and reshape to long format
  mass_tab <- zonal(mass_per_cell,  zones, "sum", na.rm = TRUE) %>%
    pivot_longer(-zone, names_to = "Year", values_to = "g_N_yr")
  area_tab <- zonal(area_with_data, zones, "sum", na.rm = TRUE) %>%
    pivot_longer(-zone, names_to = "Year", values_to = "area_m2")
  
  by_biome <- left_join(mass_tab, area_tab, by = c("zone", "Year")) %>%
    mutate(Year  = as.integer(sub("y", "", Year)),
           Biome = biome_levels[zone]) %>%
    select(Biome, Year, g_N_yr, area_m2)
  
  # pan-Arctic = sum of the biomes
  pan <- by_biome %>%
    group_by(Year) %>%
    summarise(g_N_yr = sum(g_N_yr), area_m2 = sum(area_m2), .groups = "drop") %>%
    mutate(Biome = "Pan-Arctic")
  
  bind_rows(by_biome, pan)
}


# ------------------------------------------------------------
# Step 4: N_inorg from thaw, one run per CMIP6 model
#
# Each yearly file has 12 layers (Jan-Dec) in kg N m-2 month-1.
# Sum the 12 months -> kg N m-2 yr-1, x 1000 -> g N m-2 yr-1.
# Column "run" = model name (fixation / deposition: "cmip6").
# ------------------------------------------------------------
thaw_tables <- list()
missing_runs <- character(0)

for (s in ssps) {
  for (m in models_per_ssp[[s]]) {
    
    cache_file <- file.path(cache_dir, sprintf("thawN_%s_%s_%s_%s_pd%d-%d.rds", basename(thaw_base),
                                               thaw_flux_var, s, m, baseline_start, baseline_end))
    
    if (file.exists(cache_file) && !rebuild_cache) {
      tab <- readRDS(cache_file)
      cat("Thaw N", model_labels[[m]], "SSP", s, ": read from cache\n")
    } else {
      folder <- file.path(thaw_base, paste0(m, "_2perc_baseline"), paste0("yearly_nc_", s))
      files  <- file.path(folder, sprintf(thaw_file_fmt, thaw_flux_var, s, years_needed))
      if (!all(file.exists(files))) {
        missing_runs <- c(missing_runs, paste(ssp_labels[[s]], model_labels[[m]]))
        next
      }
      
      annual_maps <- lapply(files, function(f) {
        monthly <- rast(f)
        if (xmax(monthly) > 180) monthly <- rotate(monthly)
        sum(crop(monthly, ext_sub), na.rm = TRUE) * 1000
      })
      cat("Thaw N", model_labels[[m]], "SSP", s, ":", length(annual_maps), "years loaded\n")
      
      tab <- biome_totals(rast(annual_maps), years_needed)
      tab$SSP      <- ssp_labels[[s]]
      tab$Variable <- N_inorg_name
      tab$run      <- model_labels[[m]]
      saveRDS(tab, cache_file)                       # progress saved for this run
    }
    thaw_tables[[length(thaw_tables) + 1]] <- tab
  }
}

if (length(missing_runs) > 0) {
  msg <- paste("Missing or incomplete runs:", paste(missing_runs, collapse = "; "))
  if (require_complete) stop(msg) else warning(msg)
}
thaw_table <- bind_rows(thaw_tables)
cat("\nThaw-N runs per SSP:\n")
print(thaw_table %>% distinct(SSP, run) %>% count(SSP, name = "n_models"))


# ------------------------------------------------------------
# Step 5: N deposition and N fixation (CMIP6, one run)
#
# Files hold one layer per year from 1850 on, in kg N m-2 s-1.
# x seconds per year x 1000 -> g N m-2 yr-1.
# ------------------------------------------------------------
depfix_cache <- file.path(cache_dir, sprintf("depfix_pd%d-%d.rds", baseline_start, baseline_end))

if (file.exists(depfix_cache) && !rebuild_cache) {
  depfix_table <- readRDS(depfix_cache)
  cat("Fixation / deposition: read from cache\n")
} else {
  depfix_tables <- list()
  
  for (s in ssps) {
    for (v in c(dep_name, fix_name)) {
      
      f <- if (v == dep_name) sprintf(dep_file_fmt, s) else sprintf(fix_file_fmt, s)
      if (!file.exists(f)) {
        warning("Missing file: ", f)
        next
      }
      
      r <- crop(rast(f), ext_sub)
      file_years <- 1850 + seq_len(nlyr(r)) - 1
      keep <- which(file_years %in% years_needed)
      r_gm2 <- r[[keep]] * seconds_per_year * 1000
      
      tab <- biome_totals(r_gm2, file_years[keep])
      tab$SSP      <- ssp_labels[[s]]
      tab$Variable <- v
      tab$run      <- "cmip6"
      depfix_tables[[length(depfix_tables) + 1]] <- tab
    }
  }
  depfix_table <- bind_rows(depfix_tables)
  saveRDS(depfix_table, depfix_cache)
}

if (load_only) {
  cat("\nCache filled in", cache_dir, "- stopping (load only).\n")
  quit(save = "no", status = 0)
}


# ------------------------------------------------------------
# Step 6: one annual table with all fluxes and runs, in both units
#
# value   = flux of this biome (or pan-Arctic)
#           g_m2_yr: mass / own area;  Tg_yr: mass / 1e12
# contrib = contribution to the pan-Arctic flux
#           g_m2_yr: mass / pan-Arctic area (biomes add up to pan-Arctic)
#           Tg_yr:   same as value
# run     = CMIP6 model (thaw N) or "cmip6" (fixation and deposition)
# ------------------------------------------------------------
all_runs <- bind_rows(thaw_table, depfix_table)

# pan-Arctic area per run / SSP / flux / year (needed for the contributions)
pan_area <- all_runs %>%
  filter(Biome == "Pan-Arctic") %>%
  select(run, SSP, Variable, Year, pan_area_m2 = area_m2)

all_runs <- all_runs %>%
  left_join(pan_area, by = c("run", "SSP", "Variable", "Year"))

# both units below each other (column "unit")
annual <- bind_rows(
  all_runs %>% mutate(unit = "g_m2_yr",
                      value   = g_N_yr / area_m2,
                      contrib = g_N_yr / pan_area_m2),
  all_runs %>% mutate(unit = "Tg_yr",
                      value   = g_N_yr / 1e12,
                      contrib = g_N_yr / 1e12)
) %>%
  select(unit, run, SSP, Variable, Biome, Year, value, contrib)

write_csv(annual, file.path(out_dir, "annual_N_fluxes_by_biome.csv"))



# ------------------------------------------------------------
# Step 7: present-day means (1995-2014, all SSPs pooled), per run
#         (per model for thaw N), then across models
#
# SD: thaw N                -> SD across models
#     deposition / fixation -> year-to-year SD
# ------------------------------------------------------------
present_runs <- annual %>%
  filter(Year >= baseline_start, Year <= baseline_end) %>%
  group_by(unit, run, Variable, Biome) %>%
  summarise(mean     = mean(value, na.rm = TRUE),
            contrib  = mean(contrib, na.rm = TRUE),
            sd_years = sd(value, na.rm = TRUE),
            .groups = "drop")

present <- present_runs %>%
  group_by(unit, Variable, Biome) %>%
  summarise(n_models = n(),
            sd       = if (n() > 1) sd_models(mean) else sd_years[1],   # across models / across years
            lo       = if (n() > 1) min(mean) else NA_real_,           # range across models (thaw N)
            hi       = if (n() > 1) max(mean) else NA_real_,
            sd_years = mean(sd_years),
            contrib_lo = if (n() > 1) min(contrib) else NA_real_,      # range of the class contribution
            contrib_hi = if (n() > 1) max(contrib) else NA_real_,      # (thaw N; for Tables S7, S8)
            contrib  = mean(contrib),
            mean     = mean(mean),
            .groups = "drop")

present_model <- present      # CMIP6 / model values only, kept for reference
write_csv(present_model, file.path(out_dir, "present_day_1995_2014_model_only.csv"))


# ------------------------------------------------------------
# Step 7b: present-day fixation and deposition = mean of observations
#          and CMIP6 (if pool_obs_present = TRUE)
#
# Observations exist only for the pan-Arctic, so every biome value is
# scaled by the same factor:
#   factor = ((CMIP6 pan-Arctic + observation) / 2) / CMIP6 pan-Arctic
# -> the pan-Arctic value becomes the mean of both, and the biome split
#    (shares, intensities) follows CMIP6.
# SD of the pan-Arctic value: (SD_CMIP6 + SD_obs) / 2
# Thaw N is not changed.
# ------------------------------------------------------------
if (pool_obs_present) {
  
  obs_units <- bind_rows(
    obs %>% mutate(unit = "g_m2_yr"),
    obs %>% mutate(unit = "Tg_yr",
                   obs_mean = obs_mean * area_domain / 1e12,
                   obs_sd   = obs_sd   * area_domain / 1e12)
  )
  
  pool_factors <- present_model %>%
    filter(Biome == "Pan-Arctic") %>%
    inner_join(obs_units, by = c("unit", "Variable")) %>%
    transmute(unit, Variable,
              model_pan = mean,
              obs_mean,
              pooled_pan = (mean + obs_mean) / 2,
              factor     = pooled_pan / model_pan,
              sd_pooled  = (sd + obs_sd) / 2,
              lo_pooled  = pmin(mean, obs_mean),      # range = the two estimates (CMIP6, observations)
              hi_pooled  = pmax(mean, obs_mean))
  
  cat("\nPresent-day fixation and deposition, CMIP6 vs observations vs mean of both:\n")
  print(pool_factors, width = Inf)
  
  present <- present_model %>%
    left_join(pool_factors %>% select(unit, Variable, factor, sd_pooled, lo_pooled, hi_pooled),
              by = c("unit", "Variable")) %>%
    mutate(mean    = ifelse(is.na(factor), mean,    mean    * factor),
           contrib = ifelse(is.na(factor), contrib, contrib * factor),
           sd      = ifelse(!is.na(sd_pooled) & Biome == "Pan-Arctic", sd_pooled, sd),
           lo      = ifelse(!is.na(lo_pooled) & Biome == "Pan-Arctic", lo_pooled, lo),
           hi      = ifelse(!is.na(hi_pooled) & Biome == "Pan-Arctic", hi_pooled, hi)) %>%
    select(-factor, -sd_pooled, -lo_pooled, -hi_pooled)
}

present <- present %>% mutate(text = fmt_lohi(mean, lo, hi))
write_csv(present, file.path(out_dir, "present_day_1995_2014.csv"))
cat("\nPresent day (1995-2014), pan-Arctic, mean [min, max]:\n")
print(present %>% filter(Biome == "Pan-Arctic") %>% select(unit, Variable, text), n = Inf)


# ------------------------------------------------------------
# Step 8: future anomaly (2080-2099 mean minus present-day mean), per run
#         (per model for thaw N), then across models
#
# SD: thaw N                -> SD across models of the anomaly
#     deposition / fixation -> sqrt(SD_future^2 + SD_present^2)
# ------------------------------------------------------------
future_runs <- annual %>%
  filter(Year >= future_start, Year <= future_end) %>%
  group_by(unit, run, SSP, Variable, Biome) %>%
  summarise(mean_future    = mean(value, na.rm = TRUE),
            contrib_future = mean(contrib, na.rm = TRUE),
            sd_future      = sd(value, na.rm = TRUE),
            .groups = "drop")

anomaly_runs <- future_runs %>%
  left_join(present_runs %>% select(unit, run, Variable, Biome,
                                    mean_present = mean,
                                    contrib_present = contrib,
                                    sd_present = sd_years),
            by = c("unit", "run", "Variable", "Biome")) %>%
  mutate(anomaly         = mean_future - mean_present,
         contrib_anomaly = contrib_future - contrib_present)

anomaly <- anomaly_runs %>%
  group_by(unit, SSP, Variable, Biome) %>%
  summarise(n_models        = n(),
            anomaly_sd      = if (n() > 1) sd_models(anomaly)
            else sqrt(sd_future[1]^2 + sd_present[1]^2),
            anomaly_lo      = if (n() > 1) min(anomaly) else NA_real_,
            anomaly_hi      = if (n() > 1) max(anomaly) else NA_real_,
            anomaly         = mean(anomaly),
            contrib_anomaly = mean(contrib_anomaly),
            mean_future     = mean(mean_future),
            mean_present    = mean(mean_present),
            .groups = "drop")

# absolute 2080-2099 values (used in the figures)
# SD: thaw N -> SD across models; fixation / deposition -> year-to-year SD
future <- future_runs %>%
  group_by(unit, SSP, Variable, Biome) %>%
  summarise(n_models       = n(),
            sd_future      = if (n() > 1) sd_models(mean_future) else sd_future[1],
            lo_future      = if (n() > 1) min(mean_future) else NA_real_,
            hi_future      = if (n() > 1) max(mean_future) else NA_real_,
            mean_future    = mean(mean_future),
            contrib_lo_future = if (n() > 1) min(contrib_future) else NA_real_,
            contrib_hi_future = if (n() > 1) max(contrib_future) else NA_real_,
            contrib_future = mean(contrib_future),
            .groups = "drop")

# fixation / deposition, 2080-2099 values (see future_method in Step 1)
if (pool_obs_present && future_method == "add_change") {
  # present-day value (observations + CMIP6) + model change; same baseline as thaw N
  future <- future %>%
    left_join(present %>% select(unit, Variable, Biome, pres_shown = mean, pres_contrib_shown = contrib,
                                 pres_lo = lo, pres_hi = hi),
              by = c("unit", "Variable", "Biome")) %>%
    left_join(anomaly %>% select(unit, SSP, Variable, Biome, anomaly, contrib_anomaly),
              by = c("unit", "SSP", "Variable", "Biome")) %>%
    mutate(is_depfix       = Variable %in% c(fix_name, dep_name),
           mean_future     = ifelse(is_depfix, pres_shown + anomaly, mean_future),
           contrib_future  = ifelse(is_depfix, pres_contrib_shown + contrib_anomaly, contrib_future),
           lo_future       = ifelse(is_depfix, pres_lo + anomaly, lo_future),     # range shifted by the change
           hi_future       = ifelse(is_depfix, pres_hi + anomaly, hi_future)) %>%
    select(-pres_shown, -pres_contrib_shown, -pres_lo, -pres_hi, -anomaly, -contrib_anomaly, -is_depfix)
} else if (pool_obs_present && future_method == "scale") {
  future <- future %>%
    left_join(pool_factors %>% select(unit, Variable, factor), by = c("unit", "Variable")) %>%
    mutate(across(c(mean_future, contrib_future, sd_future, lo_future, hi_future),
                  ~ ifelse(is.na(factor), .x, .x * factor))) %>%
    select(-factor)
}

# ---- changes for the text: model 2080-2099 minus model present day, all fluxes ----
change_summary <- anomaly %>%
  filter(unit == "Tg_yr", Biome == "Pan-Arctic") %>%
  mutate(change_text = fmt_lohi(anomaly, anomaly_lo, anomaly_hi)) %>%
  select(SSP, Variable, change = anomaly, change_sd = anomaly_sd, change_text) %>%
  pivot_wider(names_from = Variable, values_from = c(change, change_sd, change_text))
change_summary <- change_summary %>%
  mutate(ratio_thaw_to_fixation = .data[[paste0("change_", N_inorg_name)]] / .data[[paste0("change_", fix_name)]])

shares_total <- bind_rows(
  present %>% filter(unit == "Tg_yr", Biome == "Pan-Arctic") %>%
    transmute(period = "Present day", Variable, value = mean),
  future %>% filter(unit == "Tg_yr", Biome == "Pan-Arctic") %>%
    transmute(period = SSP, Variable, value = mean_future)
) %>%
  group_by(period) %>%
  summarise(thaw_share_pct = 100 * value[Variable == N_inorg_name] / sum(value), .groups = "drop")

# range of the share: thaw N of each model, fixation and deposition as shown (mean values)
depfix_shown <- bind_rows(
  present %>% filter(unit == "Tg_yr", Biome == "Pan-Arctic", Variable != N_inorg_name) %>%
    transmute(period = "Present day", depfix = mean),
  future %>% filter(unit == "Tg_yr", Biome == "Pan-Arctic", Variable != N_inorg_name) %>%
    transmute(period = SSP, depfix = mean_future)
) %>% group_by(period) %>% summarise(depfix = sum(depfix), .groups = "drop")
thaw_models <- bind_rows(
  present_runs %>% filter(unit == "Tg_yr", Biome == "Pan-Arctic", Variable == N_inorg_name) %>%
    transmute(period = "Present day", run, thaw = mean),
  future_runs %>% filter(unit == "Tg_yr", Biome == "Pan-Arctic", Variable == N_inorg_name) %>%
    transmute(period = SSP, run, thaw = mean_future)
)
share_range <- thaw_models %>%
  left_join(depfix_shown, by = "period") %>%
  mutate(share = 100 * thaw / (thaw + depfix)) %>%
  group_by(period) %>%
  summarise(share_min = min(share), share_max = max(share), .groups = "drop")
shares_total <- shares_total %>%
  left_join(share_range, by = "period") %>%
  mutate(text = fmt_lohi(thaw_share_pct, share_min, share_max, digits = 0))

cat("\nChange 1995-2014 -> 2080-2099 (Tg N yr-1), model future minus model present day, mean [min, max]:\n")
print(change_summary %>% select(SSP, starts_with("change_text"), ratio_thaw_to_fixation), width = Inf)
cat("\nShare of thaw-derived N in the total input (%):\n")
print(shares_total)
write_csv(change_summary, file.path(out_dir, "change_2080_2099_vs_present_Tg.csv"))
write_csv(shares_total,   file.path(out_dir, "thaw_share_of_total_input.csv"))

write_csv(anomaly, file.path(out_dir, "future_anomaly_2080_2099.csv"))
future <- future %>% mutate(text = fmt_lohi(mean_future, lo_future, hi_future))
write_csv(future,  file.path(out_dir, "future_absolute_2080_2099.csv"))
cat("\n2080-2099, pan-Arctic, mean [min, max]:\n")
print(future %>% filter(Biome == "Pan-Arctic") %>% select(unit, SSP, Variable, text), n = Inf)


# ------------------------------------------------------------
# Step 9: biome shares (% of the pan-Arctic mass flux), for the text
# ------------------------------------------------------------
shares_present <- present %>%
  filter(unit == "Tg_yr", Biome != "Pan-Arctic") %>%
  group_by(Variable) %>%
  mutate(period = "Present day", share_pct = 100 * mean / sum(mean)) %>%
  ungroup() %>%
  select(period, Variable, Biome, Tg_N_yr = mean, share_pct)

shares_future <- future %>%
  filter(unit == "Tg_yr", Biome != "Pan-Arctic") %>%
  group_by(SSP, Variable) %>%
  mutate(period = paste(SSP, "2080-2099"), share_pct = 100 * mean_future / sum(mean_future)) %>%
  ungroup() %>%
  select(period, Variable, Biome, Tg_N_yr = mean_future, share_pct)

write_csv(bind_rows(shares_present, shares_future),
          file.path(out_dir, "biome_shares.csv"))


# ------------------------------------------------------------
# Step 10: relative contributions -- flux share vs area share
#
# For every biome (present day, and future anomaly per SSP):
#   area_pct     = share of the study-domain area
#   flux_pct     = share of the pan-Arctic flux (or change)
#   density      = flux per m2 of the biome itself (g N m-2 yr-1)
#   intensity    = density / pan-Arctic density
#                  (~ flux_pct / area_pct; 1 = average, >1 = above average)
# Ratios are set to NA when the pan-Arctic value is below min_abs_for_ratio.
# ------------------------------------------------------------
area_share <- biome_area %>%
  transmute(Biome, area_Mkm2, area_pct = 100 * area / sum(area))

relative_to_pan <- function(d, panel_name) {
  d %>%
    group_by(group, Variable) %>%
    mutate(pan_density = density[Biome == "Pan-Arctic"],
           pan_contrib = contrib[Biome == "Pan-Arctic"]) %>%
    ungroup() %>%
    filter(Biome != "Pan-Arctic") %>%
    mutate(panel     = panel_name,
           ok        = abs(pan_density) >= min_abs_for_ratio,
           flux_pct  = ifelse(ok, 100 * contrib / pan_contrib, NA_real_),
           intensity = ifelse(ok, density / pan_density, NA_real_)) %>%
    select(-ok, -pan_contrib)
}

rel <- bind_rows(
  present %>%
    filter(unit == "g_m2_yr") %>%
    transmute(group = "Present day", Variable, Biome, density = mean, contrib) %>%
    relative_to_pan("Present day"),
  future %>%
    filter(unit == "g_m2_yr") %>%
    transmute(group = SSP, Variable, Biome, density = mean_future, contrib = contrib_future) %>%
    relative_to_pan("Future")
) %>%
  left_join(area_share, by = "Biome") %>%
  select(panel, group, Variable, Biome, area_Mkm2, area_pct, flux_pct,
         density, pan_density, intensity)

cat("\nRelative contributions (flux share vs area share):\n")
print(rel %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = Inf)
write_csv(rel, file.path(out_dir, "relative_contributions.csv"))


# ------------------------------------------------------------
# Step 10b: supplementary tables S7 (Tg N yr-1) and S8 (g N m-2 yr-1)
#
# Annual N inputs by land-cover class, present day and 2080-2099 per SSP, as in the
# manuscript: class values = contribution to the pan-Arctic flux (they add up to the
# pan-Arctic value; for g N m-2 yr-1: class flux / area of the whole study domain).
# N_inorg: mean [min, max] across models for classes and pan-Arctic; N fixation and
# N deposition: range only for the pan-Arctic value (see Step 7b).
# Files: table_supplementary_S7_N_inputs_Tg_yr.csv, table_supplementary_S8_N_inputs_g_m2_yr.csv
#        (formatted as in the tables) and table_supplementary_S7_S8_values.csv (numbers)
# ------------------------------------------------------------
supp_tab_units <- c(S7 = "Tg_yr", S8 = "g_m2_yr")
supp_var_names <- setNames(c("N_inorg", "N fixation", "N deposition"), variable_order)
supp_rows      <- c(biome_levels, "Pan-Arctic")
supp_periods   <- c("Present day", unname(ssp_labels))

supp_long <- bind_rows(
  present %>%
    transmute(unit, Variable, Biome, period = "Present day",
              value = ifelse(Biome == "Pan-Arctic", mean, contrib),
              lo    = ifelse(Biome == "Pan-Arctic", lo,   contrib_lo),
              hi    = ifelse(Biome == "Pan-Arctic", hi,   contrib_hi)),
  future %>%
    transmute(unit, Variable, Biome, period = SSP,
              value = ifelse(Biome == "Pan-Arctic", mean_future, contrib_future),
              lo    = ifelse(Biome == "Pan-Arctic", lo_future,   contrib_lo_future),
              hi    = ifelse(Biome == "Pan-Arctic", hi_future,   contrib_hi_future))
) %>%
  filter(unit %in% supp_tab_units) %>%
  mutate(table    = names(supp_tab_units)[match(unit, supp_tab_units)],
         Flux     = factor(supp_var_names[Variable], levels = supp_var_names),
         Biome    = factor(Biome, levels = supp_rows),
         period   = factor(period, levels = supp_periods)) %>%
  arrange(table, Flux, Biome, period)

# two decimals; small positive values as "<0.01", as in the tables
fmt2 <- function(x) ifelse(is.na(x), NA_character_,
                           ifelse(x > 0 & x < 0.005, "<0.01", sprintf("%.2f", x)))
supp_long <- supp_long %>%
  mutate(text = ifelse(is.na(lo) | is.na(hi), fmt2(value),
                       paste0(fmt2(value), " [", fmt2(lo), ", ", fmt2(hi), "]")))

write_csv(supp_long %>% select(table, unit, Flux, Biome, period, value, lo, hi, text),
          file.path(out_dir, "table_supplementary_S7_S8_values.csv"))

for (tb in names(supp_tab_units)) {
  wide <- supp_long %>%
    filter(table == tb) %>%
    select(Flux, Biome, period, text) %>%
    pivot_wider(names_from = period, values_from = text) %>%
    arrange(Flux, Biome)
  fname <- if (tb == "S7") "table_supplementary_S7_N_inputs_Tg_yr.csv" else "table_supplementary_S8_N_inputs_g_m2_yr.csv"
  write_csv(wide, file.path(out_dir, fname))
  cat("\nTable", tb, "(", supp_tab_units[[tb]], "):\n"); print(wide, n = Inf, width = Inf)
}


# ------------------------------------------------------------
# helper: grey background bands that also run under the y-axis labels
#
# bands: table with ymin, ymax (data units; -Inf / Inf = panel edge).
# Each band is a rectangle from the right edge of the panel to
# band_extend_cm left of the panel, so it covers the flux names. Needs
# coord_cartesian(clip = "off"); the axis labels are drawn on top.
# ------------------------------------------------------------
if (is.null(band_extend_cm)) {
  band_extend_cm <- tryCatch(
    max(sapply(c("N fixation", "N deposition"), function(lab)    # longest y-axis label
      grid::convertWidth(grid::grobWidth(grid::textGrob(lab, gp = grid::gpar(fontsize = axis_pt))),
                         "cm", valueOnly = TRUE))) + 0.2,
    error = function(e) 3.5)
}

band_layers <- function(bands) {
  lapply(seq_len(nrow(bands)), function(i) {
    annotation_custom(
      grid::rectGrob(x = grid::unit(1, "npc"), hjust = 1,
                     width = grid::unit(1, "npc") + grid::unit(band_extend_cm, "cm"),
                     gp = grid::gpar(fill = band_fill, col = NA)),
      xmin = -Inf, xmax = Inf, ymin = bands$ymin[i], ymax = bands$ymax[i])
  })
}


# ------------------------------------------------------------
# Step 11: Figure 1 -- pan-Arctic comparison
#
# Present-day bars = `present` (fixation and deposition pooled with the
# observations in Step 7b if pool_obs_present = TRUE). Thaw N = model only.
# Future bars = `future` (fixation and deposition: present day + model change).
# ------------------------------------------------------------
for (u in units) {
  
  # present-day bars
  fig1_present <- present %>%
    filter(unit == u, Biome == "Pan-Arctic") %>%
    mutate(value = mean,
           Type  = "Present day",
           fill  = "Present day")      # lo, hi: range
  
  # future bars (absolute 2080-2099): one per SSP
  fig1_future <- future %>%
    filter(unit == u, Biome == "Pan-Arctic") %>%
    mutate(value = mean_future,
           sd    = sd_future,
           lo    = lo_future,
           hi    = hi_future,
           Type  = "2080-2099",
           fill  = SSP)
  
  fig1_data <- bind_rows(fig1_present, fig1_future) %>%
    select(Type, Variable, fill, value, sd, lo, hi) %>%
    mutate(err_lo = if (errorbar_type == "range") lo else value - sd,     # error bars
           err_hi = if (errorbar_type == "range") hi else value + sd) %>%
    mutate(Type     = factor(Type, levels = c("Present day", "2080-2099")),
           Variable = factor(Variable, levels = variable_order),
           fill     = factor(fill, levels = c("Present day", unname(ssp_labels))),
           label_x  = ifelse(value >= 0, pmax(value, err_hi, na.rm = TRUE), pmin(value, err_lo, na.rm = TRUE)),
           hjust    = ifelse(value >= 0, -0.3, 1.3))
  
  write_csv(fig1_data, file.path(out_dir, paste0("figure1_data_", u, ".csv")))
  
  dodge <- position_dodge(width = 0.8)
  
  # background bands: grey behind the 1st and 3rd flux, white behind the 2nd
  fig1_bands <- tibble(pos = seq_along(variable_order)) %>%
    filter(pos %% 2 == 1) %>%
    mutate(ymin = pos - 0.5, ymax = pos + 0.5)
  
  fig1 <- ggplot(fig1_data, aes(x = value, y = Variable, fill = fill, group = fill)) +
    band_layers(fig1_bands) +
    geom_col(position = dodge, width = 0.75) +
    geom_errorbar(aes(xmin = err_lo, xmax = err_hi),
                  position = dodge, width = 0.2, linewidth = 0.3, na.rm = TRUE) +
    geom_text(aes(x = label_x, label = sprintf("%.2f", value), hjust = hjust),
              position = dodge, size = label_pt / .pt) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    facet_wrap(~Type, nrow = 2, scales = "free_y", labeller = as_labeller(panel_lab)) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.15))) +
    scale_y_discrete(drop = FALSE, labels = variable_labels) +
    coord_cartesian(clip = "off") +           # lets the bands run under the y labels
    scale_fill_manual(values = c("Present day" = "grey66", ssp_colours),
                      breaks = unname(ssp_labels), name = "") +
    labs(x = unit_axis_labels[[u]], y = "") +
    theme_bw(base_size = base_pt) +
    theme(panel.grid.major.y = element_blank(),
          strip.text   = element_text(face = "bold", size = base_pt, hjust = 0),
          strip.background = element_blank(),
          axis.text    = element_text(size = axis_pt),
          legend.text  = element_text(size = axis_pt),
          legend.position = "bottom")
  
  ggsave(file.path(extra_dir, paste0("N_flux_comparison_pan_arctic_", u, ".png")), fig1,
         width = fig_width_cm, height = fig_height_cm, units = "cm", dpi = fig_dpi)
  ggsave(file.path(extra_dir, paste0("N_flux_comparison_pan_arctic_", u, ".pdf")), fig1,
         width = fig_width_cm, height = fig_height_cm, units = "cm", dpi = fig_dpi)
  print(fig1)
}


# ------------------------------------------------------------
# Step 12: Figure 2 -- the same comparison split by biome
#
# Per flux: pan-Arctic bar (grey / SSP colour), and below it one thin bar
# per biome. Present-day fixation and deposition as in Step 7b (mean of
# observations and CMIP6 if pool_obs_present = TRUE); everything else is
# model output. Two versions (see fig2_modes in Step 1):
#
#   "contribution": biome bars = contribution to the pan-Arctic flux, so
#                   they add up to the pan-Arctic bar; error bars on totals.
#                   Drawn once per unit.
#   "intensity":    biome bars = flux per m2 relative to the pan-Arctic
#                   mean (from Step 10); pan-Arctic bar = 1 (dashed line).
#                   Unit-free, drawn once. n/a = pan-Arctic value ~0.
# ------------------------------------------------------------
gap_rows <- 1.2                                   # empty space between flux blocks
group_levels <- c("Present day", rev(unname(ssp_labels)))   # SSP5-8.5 on top
item_levels  <- c("Pan-Arctic", biome_levels)

# list of figures to draw: (mode, unit)
fig2_jobs <- list()
if ("contribution" %in% fig2_modes) {
  for (u in units) fig2_jobs[[length(fig2_jobs) + 1]] <- list(mode = "contribution", unit = u)
}
if ("intensity" %in% fig2_modes) {
  fig2_jobs[[length(fig2_jobs) + 1]] <- list(mode = "intensity", unit = "g_m2_yr")
}

for (job in fig2_jobs) {
  
  mode <- job$mode
  u    <- job$unit
  tag  <- if (mode == "contribution") u else "intensity"   # used in file names
  
  # 12a. one row per bar
  if (mode == "contribution") {
    
    bars_present <- present %>%
      filter(unit == u) %>%
      transmute(panel = "Present day", Variable, group = "Present day",
                item = Biome, value = contrib, sd = sd, lo = lo, hi = hi)
    
    bars_future <- future %>%
      filter(unit == u) %>%
      transmute(panel = "Future", Variable, group = SSP,
                item = Biome, value = contrib_future, sd = sd_future, lo = lo_future, hi = hi_future)
    
    bars <- bind_rows(bars_present, bars_future)
    
  } else {
    
    bars_biomes <- rel %>%
      transmute(panel, Variable, group, item = Biome, value = intensity, sd = NA_real_, lo = NA_real_, hi = NA_real_)
    
    # reference bar = 1 (left empty if all biome ratios are n/a)
    bars_totals <- bars_biomes %>%
      group_by(panel, Variable, group) %>%
      summarise(value = ifelse(all(is.na(value)), NA_real_, 1), .groups = "drop") %>%
      mutate(item = "Pan-Arctic", sd = NA_real_, lo = NA_real_, hi = NA_real_)
    
    bars <- bind_rows(bars_totals, bars_biomes)
  }
  
  bars <- bars %>%
    mutate(
      kind     = ifelse(item == "Pan-Arctic", "total", "biome"),
      sd       = ifelse(kind == "total", sd, NA),            # error bars on totals only
      err_lo   = ifelse(kind == "total", if (errorbar_type == "range") lo else value - sd, NA),
      err_hi   = ifelse(kind == "total", if (errorbar_type == "range") hi else value + sd, NA),
      fill_key = ifelse(kind == "total", group, item),
      name     = ifelse(kind == "total",
                        ifelse(group == "Present day", "Pan-Arctic", group),
                        item),
      label    = ifelse(is.na(value), "n/a", sprintf("%.2f", value)),   # value only (scenario from colour)
      label_x  = pmax(value, err_hi, 0, na.rm = TRUE)
    )
  
  # 12b. check: biome bars add up to the pan-Arctic bar (contribution only)
  if (mode == "contribution") {
    check <- bars %>%
      group_by(panel, Variable, group) %>%
      summarise(pan_arctic = sum(value[kind == "total"]),
                sum_biomes = sum(value[kind == "biome"]), .groups = "drop") %>%
      mutate(diff = sum_biomes - pan_arctic)
    cat("\nFigure 2 check (", u, "): biome sum - pan-Arctic\n")
    print(check, n = Inf)
  }
  
  # biomes shown in Figure 2 (after the check, so the pan-Arctic bars keep all biomes)
  bars <- bars %>% filter(item == "Pan-Arctic" | item %in% fig2_biomes)
  
  # 12c. y position of every bar
  #      blocks of rows per flux (bottom to top = variable_order),
  #      inside a block: group (SSP) by group, pan-Arctic bar first, then biomes
  bars <- bars %>%
    mutate(block       = match(Variable, variable_order),
           group_order = match(group, group_levels),
           item_order  = match(item, item_levels)) %>%
    arrange(panel, block, group_order, item_order) %>%
    group_by(panel, Variable) %>%
    mutate(row    = row_number() + group_gap_rows * (dense_rank(group_order) - 1),
           n_rows = max(row)) %>%
    ungroup() %>%
    mutate(y = (block - 1) * (n_rows + gap_rows) + (n_rows - row + 1) +
             0.2 * (item == "Pan-Arctic"))
  
  write_csv(bars, file.path(out_dir, paste0("figure2_data_", tag, ".csv")))
  
  # 12d. where the flux names go on the y axis (middle of each block)
  y_ticks <- bars %>%
    group_by(panel, Variable) %>%
    summarise(centre = mean(range(y)), .groups = "drop")
  ticks_present <- y_ticks %>% filter(panel == "Present day")
  ticks_future  <- y_ticks %>% filter(panel == "Future")
  
  # 12e. same x range in both panels, so the zero lines line up
  x_lo <- min(0, bars$value, bars$err_lo, na.rm = TRUE)
  x_hi <- max(0, bars$value, bars$err_hi, na.rm = TRUE)
  
  x_title  <- if (mode == "contribution") unit_axis_labels[[u]] else intensity_axis_label
  ref_line <- if (mode == "intensity") {
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey40")
  } else NULL
  
  # 12f. plot layers used by both panels
  # background bands: one per flux block, grey behind odd blocks, white behind even;
  # each band reaches halfway into the gap to the next block
  band_half_gap <- (gap_rows + 1) / 2
  fig2_bands <- function(d) {
    d %>%
      group_by(block) %>%
      summarise(ymin = min(y) - band_half_gap, ymax = max(y) + band_half_gap,
                .groups = "drop") %>%
      mutate(ymin = ifelse(block == min(block), -Inf, ymin),
             ymax = ifelse(block == max(block),  Inf, ymax)) %>%
      filter(block %% 2 == 1)
  }
  shared_layers <- list(
    geom_col(data = function(d) filter(d, kind == "total"),
             aes(x = value, y = y, fill = fill_key), orientation = "y", width = bar_width_total,
             alpha = bar_alpha_total, na.rm = TRUE),
    geom_col(data = function(d) filter(d, kind == "biome"),
             aes(x = value, y = y, fill = fill_key), orientation = "y", width = bar_width_biome,
             alpha = bar_alpha_biome, na.rm = TRUE),
    geom_errorbar(data = function(d) filter(d, !is.na(err_lo), !is.na(err_hi)),
                  aes(xmin = err_lo, xmax = err_hi, y = y),
                  orientation = "y", width = 0.5, linewidth = 0.3),
    geom_text(data = function(d) filter(d, (kind == "total" & label_total_bars) |
                                          (kind == "biome" & label_biome_bars)),
              aes(x = label_x, y = y, label = label,
                  fontface = ifelse(kind == "total", "bold", "plain")),
              hjust = -0.05, size = biome_label_pt / .pt),
    geom_vline(xintercept = 0, linewidth = 0.3),
    ref_line,
    scale_x_continuous(limits = c(x_lo, x_hi * if (label_total_bars || label_biome_bars) 1.35 else 1.05),
                       breaks = scales::breaks_pretty(n = fig2_n_xbreaks),
                       minor_breaks = if (fig2_minor_x) scales::breaks_pretty(n = 2 * fig2_n_xbreaks) else NULL,
                       expand = expansion(mult = c(0.02, 0))),
    coord_cartesian(clip = "off"),             # lets the bands run under the y labels
    scale_fill_manual(values = c("Present day" = "grey55", ssp_colours, biome_colours),
                      limits = c("Present day", unname(ssp_labels), biome_levels),
                      breaks = c(unname(ssp_labels), fig2_biomes),    # "Present day" not in legend
                      guide  = guide_legend(nrow = 2, byrow = TRUE),  # row 1: SSPs, row 2: biomes
                      name = ""),
    labs(x = x_title, y = ""),
    theme_bw(base_size = base_pt),
    theme(panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank(),
          plot.subtitle   = element_text(face = "bold", size = base_pt, hjust = 0),
          axis.text       = element_text(size = axis_pt),
          legend.text     = element_text(size = axis_pt),
          legend.key.size = unit(0.3, "cm"),
          legend.position = "bottom")
  )
  #12g
  p_present <- ggplot(filter(bars, panel == "Present day")) +
    band_layers(fig2_bands(filter(bars, panel == "Present day"))) +
    shared_layers +
    scale_y_continuous(breaks = ticks_present$centre, labels = variable_labels(ticks_present$Variable),
                       expand = expansion(add = 0.8)) +
    labs(subtitle = panel_lab[["Present day"]]) +
    guides(fill = "none") +                         # legend comes from the future panel
    theme(axis.title.x = element_blank())
  
  p_future <- ggplot(filter(bars, panel == "Future")) +
    band_layers(fig2_bands(filter(bars, panel == "Future"))) +
    shared_layers +
    scale_y_continuous(breaks = ticks_future$centre, labels = variable_labels(ticks_future$Variable),
                       expand = expansion(add = 0.8)) +
    labs(subtitle = panel_lab[["2080-2099"]])
  
  # 12h. stack them; panel heights follow the number of bars
  fig2 <- p_present / p_future +
    plot_layout(heights = c(max(p_present$data$y), max(p_future$data$y)),
                guides = "collect") &
    theme(legend.position   = "bottom",
          legend.text       = element_text(size = axis_pt),
          legend.key.size   = unit(0.25, "cm"),
          legend.box.margin = margin(t = -6),
          legend.margin     = margin(0, 0, 0, 0))
  
  ggsave(file.path(fig2_dir(tag), paste0("N_flux_comparison_by_biome_", tag, ".png")), fig2,
         width = fig_width_cm, height = fig_height_cm, units = "cm", dpi = fig_dpi)
  ggsave(file.path(fig2_dir(tag), paste0("N_flux_comparison_by_biome_", tag, ".pdf")), fig2,
         width = fig_width_cm, height = fig_height_cm, units = "cm", dpi = fig_dpi)
  print(fig2)
}


# ------------------------------------------------------------
# Step 13: done
# ------------------------------------------------------------
cat("\nDone. Tables in", out_dir, "| figures in", fig_main_dir, ",", fig_supp_dir, "and", extra_dir, "\n")