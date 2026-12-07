# =========================================================
# ALD PIPELINE (individual CMIP6 models):
#   bias correction per model, area-weighted time series,
#   individual-model plot, multi-model mean + min-max range plot,
#   bias maps, maps of z* (present day and 2080-2099), period summaries
#
# Input:
#   z* for all results: <corr_dir>/ALD_corr_<ssp>_60N_<model>.nc, the bias-corrected z*
#     written in section 3b of this script (same bias correction as in N_thaw_models.R),
#     i.e. exactly the z* behind thawed N and mineralisation (read by 4D_min_models.R)
#   gap-filled model z* (input of section 3b): input_data/ALD_<ssp>/<model>_regrid_filled.nc
#   raw model z* (bias maps / bias numbers and the raw-vs-corrected diagnostic only):
#     input_data/ALD_<ssp>/<model><ald_suffix>
#   SSP5-8.5, SSP3-7.0: Nor, MRI, MIROC6, FGOALS, E3SM
#   SSP2-4.5, SSP1-2.6: Nor, MRI, MIROC6, FGOALS
#
# Plot style (colours, theme, time-series layout, saving) comes
# from R_scripts/plot_style.R
#
# Run order of the workflow:
#   ALD_models_plot.R -> N_thaw_models.R -> 4D_min_models.R -> analysis scripts
#   (this script writes the ALD_corr files that 4D_min_models.R reads)
# =========================================================

library(terra)
library(sf)
library(ggplot2)
library(dplyr)
library(tidyr)
library(zoo)
library(rnaturalearth)
library(patchwork)   # combines time series and maps on one page

source("R_scripts/plot_style.R")   # ssp_colors, theme_paper(), plot_timeseries(), save_paper()
source("R_scripts/config.R")
# =========================================================
# 1. SETUP
# =========================================================

ext_60N <- ext(-179.95, 179.95, 60, 90)

ssps <- c("585", "370", "245", "126")
ssp_labels <- c("585" = "SSP5-8.5", "370" = "SSP3-7.0",
                "245" = "SSP2-4.5", "126" = "SSP1-2.6")

models <- c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM")   # E3SM only for 585 and 370
model_labels <- c(Nor = "NorESM2-LM", MRI = "MRI-ESM2-0", MIROC6 = "MIROC6",
                  FGOALS = "FGOALS-f3-L", E3SM = "E3SM-1-0")

# bias-corrected z* used by the thaw and mineralisation runs (written in section 3b)
corr_dir <- thaw_data_dir
dir.create(corr_dir, recursive = TRUE, showWarnings = FALSE)
# Run modes: the slow steps only need to run once.
#   write_corr = TRUE : (re)write the bias-corrected ALD_corr files (section 3b). Only needed when
#                       the input z* or the ESA reference change; afterwards set it to FALSE.
#   use_cache  = TRUE : read the per-model results of section 4 (time series, maps, bias) from
#                       results_cache, if it exists, instead of reading all NetCDF files again.
#                       Set to FALSE (or delete the cache file) after rewriting the ALD_corr files.
# For plotting only: write_corr <- FALSE, use_cache <- TRUE
write_corr <- FALSE
use_cache  <- TRUE
corr_file <- function(ssp, model) file.path(corr_dir, sprintf("ALD_corr_%s_60N_%s.nc", ssp, model))

# raw model z*, only for the bias maps / bias numbers and the raw-vs-corrected diagnostic:
#   "_regrid.nc"        = unfilled model output (model evaluation against ESA CCI)
#   "_regrid_filled.nc" = gap-filled files read by the thaw runs (the bias they removed)
ald_suffix <- "_regrid.nc"

# study domain = cells with Palmtag soil N (as domain_mask in N_thaw_models.R):
# removes ocean / non-permafrost cells that are filled in the ALD_corr files
N_file <- "input_data/TN_30deg_corr.nc"
ald_file <- function(ssp, model) file.path(paste0("input_data/ALD_", ssp), paste0(model, ald_suffix))

map_period <- c(2080, 2099)   # end-of-century maps: single year 2099 (or e.g. c(2080, 2099) for a period mean)
z_max      <- 5               # z* capped at 5 m, as in the thaw model
# figures: main text -> fig_main_dir, supplement -> fig_supp_dir, all others -> extra_dir (config.R)
extra_dir  <- extra_fig_folder("ALD_models_plot")
# Figure 2 (time series + four maps, one file): full text width of the AGU template (16.5 cm);
# 7 cm high, so that figure + caption (~6 lines) fill about half a page.
# Include in LaTeX with \includegraphics[width=\textwidth]{Fig2_zstar} (no rescaling, so the
# font sizes below are the printed sizes; AGU: text should stay readable, >= ~6 pt)
#   fig2_layout = "side":    (a) time series left | (b)-(e) maps 2 x 2 right       16.5 x 7 cm
#   fig2_layout = "stacked": (a) time series on top | (b)-(e) maps in one row below 16.5 x 8 cm
#                            (maps only ~7 % larger: four maps + two colour bars in 16.5 cm;
#                             the time series becomes wider and flatter)
fig2_layout  <- "side"
# "side" layout: the maps are limited by the HEIGHT (two rows) and by the width of the map block,
# so both have to grow together:
#   16.5 x 7 cm, widths 0.85 : 1.15 -> maps ~2.5 cm
#   16.5 x 8 cm, widths 0.75 : 1.25 -> maps ~3.0 cm  (figure + ~6-line caption ~ half a page)
# a narrower time series alone only adds white space next to the maps
fig2_widths  <- c(0.87, 1.13)           # between 0.75 : 1.25 (squashed time series) and 1 : 1
# 7.5 cm: the maps (~2.7 cm) fill both the width and the height of the map block
fig2_size_cm <- c(width = 16.5, height = 7.5)
# text sizes of Figure 2 (pt at the printed size); one point smaller than the defaults, but nothing
# below 5 pt (colour-bar numbers 5 pt; the lat/lon labels keep latlon_size in main_versions$fig2)
fig2_pt <- c(axis_title = 7, axis_text = 6, legend = 5, map_title = 5, cbar_title = 5,
             cbar_text = 5, tag = 6)
csv_dir    <- analysis_folder("ALD_models_plot")   # all tables (.csv) of this script: analysis/ALD_models_plot

bias_period <- c(2000, 2020)  # bias correction against ESA CCI (matches the observation period)
pd_period   <- c(1995, 2014)  # present day: anomalies, present-day maps, period changes (historical run only)
hist_end   <- 2014            # last historical year; same as plot_timeseries() default
# y-axis title of all z* time series: they show the change relative to pd_period (ALD_anom),
# not the depth itself; same wording as the colour bar of the change maps
zstar_anom_lab <- expression("Change in" ~ italic(z)^"*" ~ "(m)")
roll_k     <- 20              # running-mean window [yr]

# SD across models: population SD (divisor n), as cdo ensstd; set FALSE for sample SD (n - 1)
sd_population <- TRUE
sd_models <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 2) return(NA_real_)
  if (sd_population) sqrt(sum((x - mean(x))^2) / n) else sd(x)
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

# =========================================================
# 2. PRESENT-DAY SATELLITE ALD REFERENCE (ESA CCI)
# =========================================================

ALD_ESA_REF_mean <- crop(rast("input_data/ESA_ALD_files/ESA_ALD_present_day.nc", lyr = 1), ext_60N)

# =========================================================
# 3. FUNCTIONS
# =========================================================

# ---- Panel numbering: (a), (b), (c), ... for all multi-panel figures ----
roman <- function(n) letters[n]          # panel letters a, b, c, ... (AGU: no Roman numerals)
# prefix the panel titles of a facet variable with (a), (b), ... in level order
roman_panels <- function(x) {
  x  <- droplevels(factor(x))
  lv <- levels(x)
  factor(paste0("(", roman(as.integer(x)), ") ", as.character(x)),
         levels = paste0("(", roman(seq_along(lv)), ") ", lv))
}

# year of each layer (works for Date or numeric time)
layer_years <- function(r) {
  t <- time(r)
  if (inherits(t, c("Date", "POSIXt"))) as.integer(format(t, "%Y")) else as.integer(t)
}

# ---- Bias-correct one model against the ESA reference (mean over bias_period) ----
bias_correct_model <- function(r, esa_mean, ref = bias_period) {
  yrs <- layer_years(r)
  present_idx <- which(yrs >= ref[1] & yrs <= ref[2])
  if (length(present_idx) == 0) stop("No layers in the reference period")
  bias <- mean(r[[present_idx]], na.rm = TRUE) - esa_mean
  list(corrected = r - bias, bias = bias)
}

# ---- Area-weighted spatial mean, per time step ----
calc_weighted_mean_ts <- function(r) {
  w <- cellSize(r[[1]], mask = TRUE, unit = "km")
  w <- w / global(w, "sum", na.rm = TRUE)[1, 1]
  vapply(seq_len(nlyr(r)), function(i)
    global(r[[i]] * w, "sum", na.rm = TRUE)[1, 1], numeric(1))
}

# ---- Study domain (Palmtag soil N > 0) on the grid of a raster ----
N_domain <- crop(rast(N_file, lyr = 1), ext_60N)
N_domain <- ifel(!is.na(N_domain) & N_domain > 0, 1, NA)
n_domain_on <- function(r) {
  if (compareGeom(r, N_domain, stopOnError = FALSE)) N_domain else resample(N_domain, r[[1]], method = "near")
}

# ---- One model and SSP: read the run's z*, aggregate; bias from the raw file ----
process_model <- function(ssp, model) {
  fc <- corr_file(ssp, model)
  fr <- ald_file(ssp, model)
  if (!file.exists(fc)) return(NULL)
  cat("Processing", ssp_labels[[ssp]], model, "\n")
  
  # z* of the thaw runs (bias-corrected and limited to 0-5 m in N_thaw_models.R)
  zc <- crop(rast(fc), ext_60N)
  zc <- mask(zc, n_domain_on(zc))                  # same domain as the thawed-N results
  esa_on_zc <- if (compareGeom(zc, ALD_ESA_REF_mean, stopOnError = FALSE)) ALD_ESA_REF_mean else
    resample(ALD_ESA_REF_mean, zc, method = "near")
  yrs <- layer_years(zc)
  
  # raw model z* on the ESA grid: bias (model 2000-2020 mean minus ESA) and raw time series
  bias <- NULL; raw_ts <- rep(NA_real_, length(yrs))
  if (file.exists(fr)) {
    r <- crop(rast(fr), ext_60N)
    if (!compareGeom(r, ALD_ESA_REF_mean, stopOnError = FALSE)) r <- resample(r, ALD_ESA_REF_mean, method = "near")
    r      <- mask(r, n_domain_on(r))              # bias and raw series on the same domain
    bias   <- bias_correct_model(r, ALD_ESA_REF_mean)$bias
    raw    <- calc_weighted_mean_ts(r)
    raw_ts <- raw[match(yrs, layer_years(r))]
  } else warning("Raw z* not found (no bias map for this run): ", fr)
  
  # end-of-century and present-day maps: means of the run's z*
  fu_map <- mean(zc[[which(yrs >= map_period[1] & yrs <= map_period[2])]], na.rm = TRUE)
  pd_map <- mean(zc[[which(yrs >= pd_period[1]  & yrs <= pd_period[2])]],  na.rm = TRUE)
  bp_map <- mean(zc[[which(yrs >= bias_period[1] & yrs <= bias_period[2])]], na.rm = TRUE)
  
  list(
    df = data.frame(
      Year      = yrs,
      ALD       = calc_weighted_mean_ts(zc),
      ALD_raw   = raw_ts,
      Model     = model_labels[[model]],
      SSP       = ssp_labels[[ssp]]
    ),
    bias   = bias,
    fu_map = fu_map,
    pd_map = pd_map,
    bp_map = bp_map,                               # 2000-2020 mean, for the check against ESA
    esa    = esa_on_zc
  )
}

# =========================================================
# 3b. WRITE THE BIAS-CORRECTED z* (ALD_corr files in corr_dir)
#     Same steps as in N_thaw_models.R, so these files contain exactly the z* behind the
#     thawed N; 4D_min_models.R reads them to distribute the thawed N over depth.
#       - gap-filled model z*, 1850-2099, on the grid of the Palmtag N data
#       - bias = model mean 2000-2020 minus ESA CCI, subtracted from the whole series
#       - z* limited to 0-5 m, one layer per year (dated 1 July)
# =========================================================
filled_suffix <- "_regrid_filled.nc"   # gap-filled model z*, as read by N_thaw_models.R
years_keep    <- 1850:2099
N_grid        <- crop(rast(N_file, lyr = 1), ext_60N)   # grid of the N data (N_org in N_thaw_models.R)

write_zstar_corr <- function(ssp, model) {
  f_in <- file.path(paste0("input_data/ALD_", ssp), paste0(model, filled_suffix))
  if (!file.exists(f_in)) return(invisible(NULL))
  
  # model z*, 1850-2099
  z_star_model <- crop(rast(f_in), ext_60N)
  years <- layer_years(z_star_model)
  keep  <- which(years %in% years_keep)
  if (length(keep) != length(years_keep)) {
    stop("ALD file does not contain all years 1850-2099 (found ", length(keep), " layers): ", f_in)
  }
  z_star_model <- z_star_model[[keep]]
  years        <- years[keep]
  
  # same grid as the N data (nearest neighbour)
  if (!compareGeom(z_star_model, N_grid, stopOnError = FALSE)) {
    z_star_model <- resample(z_star_model, N_grid, method = "near")
  }
  
  # bias correction: model mean 2000-2020 minus ESA CCI, subtracted from every year
  present_idx <- which(years >= bias_period[1] & years <= bias_period[2])
  bias   <- mean(z_star_model[[present_idx]], na.rm = TRUE) - ALD_ESA_REF_mean
  z_star <- z_star_model - bias
  z_star[z_star < 0]     <- 0
  z_star[z_star > z_max] <- z_max
  terra::time(z_star) <- as.Date(paste0(years, "-07-01"))
  
  writeCDF(
    z_star,
    corr_file(ssp, model),
    overwrite = TRUE, varname = "ALD",
    longname = "Bias-corrected active layer depth", unit = "m"
  )
  cat("Written", corr_file(ssp, model), "\n")
}

if (write_corr) {
  for (s in ssps) for (m in models) write_zstar_corr(s, m)
}

# =========================================================
# 4. RUN FOR ALL MODELS AND SCENARIOS
# =========================================================

results_cache <- file.path(csv_dir, "ALD_results_cache.rds")
raster_items  <- c("bias", "fu_map", "pd_map", "bp_map", "esa")   # SpatRasters: wrap() to save them

if (use_cache && !write_corr && file.exists(results_cache)) {
  cat("Reading the per-model results from", results_cache, "(set use_cache <- FALSE to recompute)\n")
  results <- lapply(readRDS(results_cache), function(r) {
    for (it in intersect(raster_items, names(r))) if (!is.null(r[[it]])) r[[it]] <- unwrap(r[[it]])
    r
  })
} else {
  results <- list()
  for (s in ssps) for (m in models) {
    res <- process_model(s, m)
    if (!is.null(res)) results[[paste(s, m, sep = "_")]] <- res
  }
  # save for the next run (terra rasters cannot be saved directly: wrap() them first)
  saveRDS(lapply(results, function(r) {
    for (it in intersect(raster_items, names(r))) if (!is.null(r[[it]])) r[[it]] <- wrap(r[[it]])
    r
  }), results_cache)
  cat("Per-model results saved to", results_cache, "\n")
}

df_models <- bind_rows(lapply(results, `[[`, "df")) %>%
  mutate(SSP = factor(SSP, levels = names(ssp_colors)))

cat("\nModels per SSP:\n")
print(df_models %>% distinct(SSP, Model) %>% count(SSP, name = "n_models"))

write.csv(df_models, file.path(csv_dir, "ALD_60N_bias_corrected_per_model.csv"), row.names = FALSE)


# ---- Check: 2000-2020 mean of the run's z* against ESA CCI ----
# exact (0) where the thaw script did not have to limit z* to 0-5 m and the cell was not
# gap-filled; differences show where clamping or filling changed the corrected z*
for (key in names(results)) {
  d <- results[[key]]$bp_map - terra::clamp(results[[key]]$esa, 0, z_max, values = TRUE)
  cat(sprintf("%-12s | mean |z*(2000-2020) - ESA| = %.3f m | max = %.2f m\n",
              key, global(abs(d), "mean", na.rm = TRUE)[1, 1], global(abs(d), "max", na.rm = TRUE)[1, 1]))
}
# =========================================================
# 5. ANOMALY (relative to present day, 1995-2014) AND 20-YR RUNNING MEAN, PER MODEL
# =========================================================

df_models <- df_models %>%
  group_by(SSP, Model) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(
    ALD_anom    = ALD - mean(ALD[Year >= pd_period[1] & Year <= pd_period[2]], na.rm = TRUE),
    ALD_anom_20 = rollmean(ALD_anom, k = roll_k, fill = NA, align = "center")
  ) %>%
  ungroup()

# =========================================================
# 6. PLOT 1: INDIVIDUAL MODELS (coloured by SSP)
#    thin = annual, thick = 20-yr running mean; historical part in grey
# =========================================================

df_ind <- df_models %>%
  mutate(colour_group = ifelse(Year <= hist_end, "Historical", as.character(SSP)),
         line_id = paste(SSP, Model))

ind_colours <- c(ssp_colors, "Historical" = "grey40")

# envelope (min-max across models) of the 20-yr running mean, per SSP
df_env <- df_ind %>%
  filter(is.finite(ALD_anom_20)) %>%
  mutate(env_group = ifelse(Year <= hist_end, "Historical", as.character(SSP))) %>%
  group_by(env_group, Year) %>%
  summarise(ymin = min(ALD_anom_20), ymax = max(ALD_anom_20), .groups = "drop")

# repeat the last historical year in each SSP envelope so the bands connect at 2014/2015
df_env <- bind_rows(
  df_env,
  df_env %>% filter(Year == hist_end) %>% select(-env_group) %>%
    tidyr::crossing(env_group = levels(df_ind$SSP))
)

p_models <- ggplot(df_ind, aes(x = Year, group = interaction(line_id, colour_group))) +
  geom_ribbon(data = df_env, inherit.aes = FALSE,
              aes(x = Year, ymin = ymin, ymax = ymax, fill = env_group, group = env_group),
              alpha = 0.15) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = hist_end + 0.5, linetype = "dashed", linewidth = 0.3) +
  geom_line(aes(y = ALD_anom, colour = colour_group), linewidth = 0.15, alpha = 0.35) +
  geom_line(aes(y = ALD_anom_20, colour = colour_group, linetype = Model), linewidth = 0.5,
            na.rm = TRUE) +
  scale_colour_manual(values = ind_colours, breaks = names(ssp_colors), name = NULL) +
  scale_fill_manual(values = ind_colours, guide = "none") +
  scale_linetype_manual(values = c("solid", "dashed", "dotted", "dotdash", "longdash"),
                        name = NULL) +
  scale_y_reverse() +
  scale_x_continuous(limits = c(1850, 2100), breaks = seq(1900, 2100, 50)) +
  labs(x = "Year", y = zstar_anom_lab) +  
  theme_paper() +
  theme(legend.position = "bottom", legend.box = "vertical")

print(p_models)
save_paper(p_models, file.path(extra_dir, "Fig_ALD_individual_models"), width = 8.5, height = 6)

# =========================================================
# 6b. PLOT 1b: INDIVIDUAL MODELS, one panel per SSP, models by colour
#     annual values (no running mean); band = min-max across models of the annual values
# =========================================================
model_cols <- c("NorESM2-LM" = "#004488", "MRI-ESM2-0" = "#DDAA33", "MIROC6" = "#BB5566",
                "FGOALS-f3-L"  = "#66CCEE", "E3SM-1-0"   = "#000000")   # Tol high contrast + light blue + black:
# distinguishable in all colour-vision types

df_env_ssp <- df_models %>%
  filter(is.finite(ALD_anom)) %>%
  group_by(SSP, Year) %>%
  summarise(ymin = min(ALD_anom), ymax = max(ALD_anom), .groups = "drop")

df_models_facet <- df_models %>% mutate(SSP_panel = roman_panels(SSP))
panel_lookup    <- setNames(levels(df_models_facet$SSP_panel), levels(droplevels(df_models$SSP)))
df_env_ssp      <- df_env_ssp %>%
  mutate(SSP_panel = factor(panel_lookup[as.character(SSP)], levels = levels(df_models_facet$SSP_panel)))

p_models_facet <- ggplot(df_models_facet, aes(x = Year)) +
  geom_ribbon(data = df_env_ssp, inherit.aes = FALSE,
              aes(x = Year, ymin = ymin, ymax = ymax, fill = SSP), alpha = 0.15) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = hist_end + 0.5, linetype = "dashed", linewidth = 0.3) +
  geom_line(aes(y = ALD_anom, colour = Model), linewidth = 0.3) +
  scale_colour_manual(values = model_cols, breaks = names(model_cols), name = NULL) +
  scale_fill_manual(values = ssp_colors, guide = "none") +
  scale_y_reverse() +
  scale_x_continuous(limits = c(1850, 2100), breaks = seq(1900, 2100, 50)) +
  facet_wrap(~ SSP_panel, ncol = 2) +
  labs(x = "Year", y = zstar_anom_lab) +
  theme_paper() +
  theme(legend.position = "bottom",
        strip.text      = element_text(size = 6, face = "bold"),
        panel.spacing   = unit(0.4, "cm")) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.8)))

print(p_models_facet)
save_paper(p_models_facet, file.path(fig_supp_dir, "Fig_ALD_individual_models_by_SSP"), width = 15, height = 10)
# =========================================================
# 7. MULTI-MODEL MEAN, MIN AND MAX (across models, per SSP and year); SD kept for reference
# =========================================================

df_anom <- df_models %>%
  group_by(SSP, Year) %>%
  summarise(
    n_models         = sum(is.finite(ALD_anom)),
    Mean             = mean(ALD, na.rm = TRUE),          # absolute, bias corrected
    SD               = sd_models(ALD),
    Mean_anom        = mean(ALD_anom, na.rm = TRUE),
    SD_anom          = sd_models(ALD_anom),
    Rolling_Mean_ALD = mean(ALD_anom_20, na.rm = TRUE),
    Rolling_STD_ALD  = sd_models(ALD_anom_20),
    Min_anom         = min_models(ALD_anom),
    Max_anom         = max_models(ALD_anom),
    Rolling_Min_ALD  = min_models(ALD_anom_20),
    Rolling_Max_ALD  = max_models(ALD_anom_20),
    .groups = "drop"
  ) %>%
  mutate(
    Rolling_Mean_ALD = ifelse(is.nan(Rolling_Mean_ALD), NA, Rolling_Mean_ALD),
    Period = ifelse(Year <= hist_end, "Before 2015", "After 2015")
  )

write.csv(df_anom, file.path(csv_dir, "ALD_60N_multimodel_mean_range.csv"), row.names = FALSE)

# =========================================================
# 8. PLOT 2 results are reported  as mean [min, max], see 8b (Fig2_ALD, min-max range). Saved as Fig2_ALD_sd for reference.
# =========================================================

ALD_plot <- plot_timeseries(
  df_anom,
  y        = "Mean_anom",          # annual multi-model mean (thin line)
  y20      = "Rolling_Mean_ALD",   # 20-yr running mean (thick line, ribbon centre)
  sd       = "Rolling_STD_ALD",    # ribbon half-width: SD across models
  ylab = zstar_anom_lab,
  reverse  = TRUE,
  zero     = TRUE,
  hist_end = hist_end
)

print(ALD_plot)
save_paper(ALD_plot, file.path(extra_dir, "Fig2_ALD_sd"), width = 8.5, height = 6)

# =========================================================
# 8b. PLOT 2b (main): MULTI-MODEL MEAN + MIN-MAX RANGE across models (20-yr running mean)
# =========================================================
df_range_hist <- df_models %>%                       # historical: one grey band over all models
  filter(Year <= hist_end, is.finite(ALD_anom_20)) %>%
  group_by(Year) %>%
  summarise(ymin = min(ALD_anom_20), ymax = max(ALD_anom_20), .groups = "drop")
df_range_fut <- df_models %>%
  filter(Year > hist_end, is.finite(ALD_anom_20)) %>%
  group_by(SSP, Year) %>%
  summarise(ymin = min(ALD_anom_20), ymax = max(ALD_anom_20), .groups = "drop")

ALD_plot_range <- plot_timeseries(
  df_anom,
  y        = "Mean_anom",
  y20      = "Rolling_Mean_ALD",
  sd       = NULL,                 # no SD ribbon; the min-max ribbons are added below
  ylab     = zstar_anom_lab,
  reverse  = TRUE,
  zero     = TRUE,
  hist_end = hist_end
) +
  geom_ribbon(data = df_range_hist, inherit.aes = FALSE,
              aes(x = Year, ymin = ymin, ymax = ymax), fill = "grey40", alpha = 0.2) +
  geom_ribbon(data = df_range_fut, inherit.aes = FALSE,
              aes(x = Year, ymin = ymin, ymax = ymax, fill = SSP, group = SSP), alpha = 0.2)
n_l <- length(ALD_plot_range$layers)                 # ribbons to the back, lines on top
ALD_plot_range$layers <- ALD_plot_range$layers[c((n_l - 1):n_l, 1:(n_l - 2))]

print(ALD_plot_range)
save_paper(ALD_plot_range, file.path(extra_dir, "Fig2_ALD"), width = 8.5, height = 6)          # panel (a) of Figure 2 on its own
save_paper(ALD_plot_range, file.path(extra_dir, "Fig2_ALD_minmax"), width = 8.5, height = 6)   # same, old name

# =========================================================
# 8c. PLOT 2c: ALL MODEL RUNS AS THIN LINES
#     historical (1850-2014): multi-model mean, black, bold, on a grey background;
#     2015-2099: every model run as a thin line, coloured by scenario (annual values),
#     so the spread of the ensemble is visible without identifying single models
# =========================================================
spag_alpha <- 0.45     # transparency of the individual model lines
spag_lwd   <- 0.25     # line width of the individual model lines
hist_lwd   <- 0.5      # line width of the historical mean

# historical: each model averaged over its SSP runs first (identical up to 2014 apart from the
# bias correction), then the mean across the models
df_hist_mean <- df_models %>%
  filter(Year <= hist_end) %>%
  group_by(Model, Year) %>%
  summarise(ALD_anom = mean(ALD_anom, na.rm = TRUE), .groups = "drop") %>%
  group_by(Year) %>%
  summarise(ALD_anom = mean(ALD_anom, na.rm = TRUE), .groups = "drop")

# scenario runs, including the last historical year so each line starts where history ends
df_spag <- df_models %>%
  filter(Year >= hist_end) %>%
  mutate(run = paste(SSP, Model),
         SSP = factor(SSP, levels = rev(names(ssp_colors))))   # SSP1-2.6 drawn last (on top)

p_spag <- ggplot() +
  annotate("rect", xmin = -Inf, xmax = hist_end + 0.5, ymin = -Inf, ymax = Inf,
           fill = "grey90", colour = NA) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_line(data = df_spag %>% arrange(SSP),
            aes(x = Year, y = ALD_anom, colour = SSP, group = run),
            linewidth = spag_lwd, alpha = spag_alpha) +
  geom_line(data = df_hist_mean, aes(x = Year, y = ALD_anom),
            colour = "black", linewidth = hist_lwd) +
  scale_colour_manual(values = ssp_colors, breaks = names(ssp_colors), name = NULL) +
  scale_y_reverse() +
  scale_x_continuous(limits = c(1850, 2100), breaks = seq(1850, 2100, 50), expand = c(0, 0)) +
  labs(x = "Year", y = zstar_anom_lab) +
  theme_paper() +
  theme(legend.position = "bottom",
        panel.grid      = element_blank(),
        plot.margin     = margin(5, 10, 5, 5)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.8, alpha = 1)))

print(p_spag)
save_paper(p_spag, file.path(extra_dir, "Fig2_ALD_all_runs"), width = 8.5, height = 6)

# =========================================================
# 9. MAPS: helpers, bias maps
# =========================================================

polar_crs <- "+proj=stere +lat_0=90 +lat_ts=71 +lon_0=0 +datum=WGS84 +units=m"
coastlines_polar <- st_transform(ne_countries(scale = "medium", returnclass = "sf"), crs = polar_crs)

to_polar_df <- function(r, label) {
  d <- as.data.frame(project(r, polar_crs, res = 25000, method = "bilinear"), xy = TRUE, na.rm = TRUE)
  names(d)[3] <- "value"
  d$panel <- label
  d
}

# compact theme for small multi-panel maps (titles go in the figure caption)
map_theme <- function() {
  theme_minimal(base_size = 5) +
    theme(plot.background   = element_rect(fill = "white", colour = NA),
          panel.grid        = element_line(color = "grey90", linewidth = 0.1),
          axis.text         = element_blank(),
          axis.ticks        = element_blank(),
          strip.text        = element_text(face = "bold", size = 5, margin = margin(0, 0, 1, 0)),
          panel.spacing     = unit(1, "mm"),
          legend.position   = "bottom",
          legend.key.width  = unit(1.2, "cm"),
          legend.key.height = unit(0.15, "cm"),
          legend.title      = element_text(size = 5, vjust = 1),
          legend.text       = element_text(size = 4.5),
          legend.margin     = margin(0, 0, 0, 0),
          legend.box.margin = margin(-2, 0, 0, 0),
          plot.margin       = margin(1, 1, 1, 1))
}

map_plot <- function(d, fill_scale, ncol, number = TRUE) {
  if (number && length(unique(d$panel)) > 1) d$panel <- roman_panels(d$panel)   # (a), (b), ...
  ggplot() +
    geom_raster(data = d, aes(x = x, y = y, fill = value)) +
    geom_sf(data = coastlines_polar, fill = NA, color = "grey20", linewidth = 0.1) +
    coord_sf(xlim = range(d$x), ylim = range(d$y), crs = polar_crs, expand = FALSE) +
    fill_scale +
    facet_wrap(~ panel, ncol = ncol) +
    labs(x = NULL, y = NULL) +
    map_theme()
}

# ---- 9a. bias per SSP (multi-model mean bias, model minus ESA, 2000-2020) ----
bias_all <- bind_rows(lapply(ssps, function(s) {
  keys <- grep(paste0("^", s, "_"), names(results), value = TRUE)
  to_polar_df(mean(rast(Filter(Negate(is.null), lapply(results[keys], `[[`, "bias"))), na.rm = TRUE), ssp_labels[[s]])
})) %>%
  mutate(panel = factor(panel, levels = names(ssp_colors)))

max_abs_bias <- max(abs(bias_all$value), na.rm = TRUE)
bias_scale <- scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                                   limits = c(-max_abs_bias, max_abs_bias), name = "Bias in z* (m)")

p_bias <- map_plot(bias_all, bias_scale, ncol = 2)
print(p_bias)
save_paper(p_bias, file.path(extra_dir, "map_zstar_bias_by_SSP"), width = 15, height = 12)

# ---- 9b. bias per model (each model averaged over its SSPs; up to 2014 identical) ----
bias_model <- bind_rows(lapply(models, function(m) {
  keys <- grep(paste0("_", m, "$"), names(results), value = TRUE)
  if (length(keys) == 0) return(NULL)
  to_polar_df(mean(rast(Filter(Negate(is.null), lapply(results[keys], `[[`, "bias"))), na.rm = TRUE), model_labels[(m)])
})) %>%
  mutate(panel = factor(panel, levels = unname(model_labels)))

max_abs_bias_m <- max(abs(bias_model$value), na.rm = TRUE)
# supplementary figure: panels (a)-(e), one per model; lat/lon labels in panel (a) only
p_bias_model <- map_plot(bias_model,
                         scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                                              limits = c(-max_abs_bias_m, max_abs_bias_m),
                                              name = expression("Bias in" ~ italic(z)^"*" ~ "(m)")),
                         ncol = 3) +
  latlon_labels(polar_crs, size = 1.6, bold = TRUE, box = TRUE,
                facet_var = "panel", facet_value = levels(roman_panels(bias_model$panel))[1]) +
  # colour bar in the empty sixth slot (5 models in 3 columns), so the maps can be larger
  theme(legend.position   = c(0.83, 0.25),
        legend.direction  = "vertical",
        legend.key.width  = unit(0.25, "cm"),
        legend.key.height = unit(0.6, "cm"),
        legend.title      = element_text(size = 6),
        legend.text       = element_text(size = 5.5))
print(p_bias_model)
save_paper(p_bias_model, file.path(fig_supp_dir, "map_zstar_bias_by_model"), width = 15, height = 9)


# =========================================================
# 10. RAW VS. BIAS-CORRECTED (SSP5-8.5 multi-model mean, diagnostic)
# =========================================================

p_compare <- df_models %>%
  filter(SSP == "SSP5-8.5") %>%
  summarise(raw = mean(ALD_raw, na.rm = TRUE), corrected = mean(ALD), .by = Year) %>%
  pivot_longer(c(raw, corrected), names_to = "type", values_to = "ald") %>%
  ggplot(aes(x = Year, y = ald, colour = type)) +
  geom_line(linewidth = 0.4) +
  scale_colour_manual(values = c(raw = "grey40", corrected = "red"),
                      labels = c(raw = "Not corrected", corrected = "Bias corrected"), name = NULL) +
  labs(title = "SSP5-8.5: raw vs ESA bias-corrected z*", x = "Year", y = "z* (m)") +
  theme_paper()

print(p_compare)

# =========================================================
# 11. PERIOD SUMMARIES AND CHANGES
#     computed per model first, then mean [min, max] across models (SD kept in the csv)
# =========================================================

period_mean <- function(y0, y1) {
  df_models %>%
    filter(Year >= y0, Year <= y1) %>%
    group_by(SSP, Model) %>%
    summarise(ALD = mean(ALD, na.rm = TRUE), .groups = "drop")
}

per_model <- period_mean(1850, 1900) %>% rename(ALD_PI = ALD) %>%
  left_join(period_mean(pd_period[1], pd_period[2]) %>% rename(ALD_PD = ALD), by = c("SSP", "Model")) %>%
  left_join(period_mean(2080, 2099) %>% rename(ALD_FU = ALD), by = c("SSP", "Model")) %>%
  mutate(delta_PD_PI = ALD_PD - ALD_PI,
         delta_FU_PD = ALD_FU - ALD_PD)

decades_PI_PD <- (mean(pd_period[1]:pd_period[2]) - mean(1850:1900)) / 10
decades_PD_FU <- (mean(2080:2099) - mean(pd_period[1]:pd_period[2])) / 10

summary_changes <- per_model %>%
  group_by(SSP) %>%
  summarise(
    n_models          = n(),
    ALD_FU_mean       = mean(ALD_FU),        ALD_FU_sd       = sd_models(ALD_FU),
    delta_FU_PD_mean  = mean(delta_FU_PD),   delta_FU_PD_sd  = sd_models(delta_FU_PD),
    delta_PD_PI_mean  = mean(delta_PD_PI),   delta_PD_PI_sd  = sd_models(delta_PD_PI),
    ALD_FU_min        = min(ALD_FU),         ALD_FU_max      = max(ALD_FU),
    delta_FU_PD_min   = min(delta_FU_PD),    delta_FU_PD_max = max(delta_FU_PD),
    delta_PD_PI_min   = min(delta_PD_PI),    delta_PD_PI_max = max(delta_PD_PI),
    label_FU          = fmt_range(delta_FU_PD, unit = "m"),
    label_ALD_FU      = fmt_range(ALD_FU, unit = "m"),
    label_rate_FU     = fmt_range(100 * delta_FU_PD / decades_PD_FU, digits = 1, unit = "cm per decade"),
    .groups = "drop"
  ) %>%
  mutate(
    rate_FU_cm_per_decade    = 100 * delta_FU_PD_mean / decades_PD_FU,
    rate_FU_cm_per_decade_sd = 100 * delta_FU_PD_sd   / decades_PD_FU,
    rate_PI_cm_per_decade    = 100 * delta_PD_PI_mean / decades_PI_PD,
    rate_PI_cm_per_decade_sd = 100 * delta_PD_PI_sd   / decades_PI_PD
  )

cat("\n=== Per model ===\n");  print(per_model, n = Inf, width = Inf)
cat("\n=== Multi-model mean [min, max] ===\n")
print(summary_changes %>% select(SSP, n_models, label_FU, label_ALD_FU, label_rate_FU), width = Inf)


# =========================================================
# 12. NUMBERS FOR THE RESULTS TEXT
# =========================================================

# ---- (1) Historical deepening: 1995-2014 relative to 1850-1900 ----
# Up to 2014 each model has the same historical run in every SSP, so first average
# each model over its SSPs, then take mean [min, max] across the 5 models
hist_change <- per_model %>%
  group_by(Model) %>%
  summarise(delta = mean(delta_PD_PI), .groups = "drop")

cat("\n(1) ALD change 1850-1900 -> 1995-2014:",
    fmt_range(hist_change$delta, unit = "m"),
    sprintf("(n = %d models)\n", nrow(hist_change)))
print(hist_change)

# ---- (2) Future deepening: 2080-2099 relative to 1995-2014, per SSP ----
cat("\n(2) ALD change 1995-2014 -> 2080-2099:\n")
summary_changes %>%
  transmute(SSP, n_models, text = label_FU) %>%
  print()

# ---- (3) Present-day model bias against ESA CCI (area-weighted pan-Arctic mean) ----
bias_df <- bind_rows(lapply(names(results), function(key) {
  b <- results[[key]]$bias
  if (is.null(b)) return(NULL)
  w <- cellSize(b, mask = TRUE, unit = "km")
  data.frame(
    SSP   = ssp_labels[[sub("_.*", "", key)]],
    Model = model_labels[[sub("^[0-9]+_", "", key)]],
    bias  = global(b * w, "sum", na.rm = TRUE)[1, 1] / global(w, "sum", na.rm = TRUE)[1, 1]
  )
}))

bias_per_model <- bias_df %>%
  group_by(Model) %>%
  summarise(bias = mean(bias), .groups = "drop")

cat("\n(3) Present-day bias (model - ESA), pan-Arctic mean:",
    fmt_range(bias_per_model$bias, unit = "m"),
    sprintf("(n = %d models)\n", nrow(bias_per_model)))
print(bias_per_model)

write.csv(per_model, file.path(csv_dir, "ALD_period_changes_per_model.csv"), row.names = FALSE)
write.csv(summary_changes, file.path(csv_dir, "ALD_period_changes_summary.csv"),   row.names = FALSE)


# =========================================================
# 13. MAPS OF z*: present day (1995-2014) and map_period, per SSP
#     (multi-model mean of the bias-corrected z*)
# =========================================================
map_label <- if (map_period[1] == map_period[2]) as.character(map_period[1]) else
  paste0(map_period[1], "\u2013", map_period[2])

mm_map <- function(s, what) {
  keys <- grep(paste0("^", s, "_"), names(results), value = TRUE)
  mean(rast(lapply(results[keys], `[[`, what)), na.rm = TRUE)
}
fu_mean_maps <- setNames(lapply(ssps, mm_map, what = "fu_map"), ssps)
pd_mean_maps <- setNames(lapply(ssps, mm_map, what = "pd_map"), ssps)

ssp_order   <- ssps[match(names(ssp_colors), ssp_labels[ssps])]        # SSP1-2.6 ... SSP5-8.5
panel_pd    <- setNames(paste0(ssp_labels[ssps], " (", pd_period[1], "\u2013", pd_period[2], ")"), ssps)
panel_ssp   <- setNames(paste0(ssp_labels[ssps], " (", map_label, ")"), ssps)
zmap_df <- bind_rows(
  bind_rows(lapply(ssps, function(s) to_polar_df(pd_mean_maps[[s]], panel_pd[[s]]))),
  bind_rows(lapply(ssps, function(s) to_polar_df(fu_mean_maps[[s]], panel_ssp[[s]])))
) %>%
  mutate(panel = factor(panel, levels = as.vector(rbind(panel_pd[ssp_order], panel_ssp[ssp_order]))))

zstar_scale <- scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, z_max),
                                    breaks = 0:z_max, oob = scales::squish,
                                    name = expression(italic(z)^"*" ~ "(m)"))
p_zstar <- map_plot(zmap_df, zstar_scale, ncol = 4)    # rows: SSP pairs (present day, map_period)
print(p_zstar)
save_paper(p_zstar, file.path(extra_dir, "map_zstar_present_future"), width = 15, height = 9)

# ---- 13b. map rows for the paper (15 x 6 cm each, one shared 0-5 m scale) ----
#   main text:     SSP1-2.6 and SSP5-8.5, present day and map_period
#   supplementary: SSP2-4.5 and SSP3-7.0, present day and map_period
map_row <- function(panels, ncol = 2) {
  d <- zmap_df %>% filter(panel %in% panels) %>%
    mutate(panel = factor(as.character(panel), levels = panels))
  map_plot(d, zstar_scale, ncol = ncol) +
    theme(legend.position   = "right",
          legend.key.width  = unit(0.15, "cm"),
          legend.key.height = unit(0.9, "cm"),
          legend.title      = element_text(size = 5, vjust = 0.5),
          legend.box.margin = margin(0, 0, 0, -2),
          strip.text        = element_text(size = 4.5, face = "bold", margin = margin(0, 0, 0.5, 0)))
}

# rows = SSP; columns = present day (1995-2014) | map_period
panels_main <- unname(c(panel_pd["126"], panel_ssp["126"], panel_pd["585"], panel_ssp["585"]))
panels_supp <- unname(c(panel_pd["245"], panel_ssp["245"], panel_pd["370"], panel_ssp["370"]))

p_map_main <- map_row(panels_main)
p_map_supp <- map_row(panels_supp)
print(p_map_main); print(p_map_supp)
save_paper(p_map_main, file.path(extra_dir, "map_zstar_main"), width = 15, height = 6)
save_paper(p_map_supp, file.path(extra_dir, "map_zstar_supplement"), width = 15, height = 6)
# ---- 13c. one page (15 x 12 cm): time series of all models (a) + main map row (b) ----
p_page <- (p_models + theme(legend.box.spacing = unit(1, "mm"),
                            legend.key.size    = unit(0.3, "cm"),
                            legend.spacing.y   = unit(0, "mm"))) /
  p_map_main +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 7, face = "bold"))

print(p_page)
# combined page not saved (time series and maps are saved separately)
# save_paper(p_page, file.path(extra_dir, "Fig_zstar_timeseries_maps"), width = 15, height = 12)

# change map: map_period minus present day of the same SSP (multi-model mean)
dmap_df <- bind_rows(lapply(ssps, function(s)
  to_polar_df(fu_mean_maps[[s]] - pd_mean_maps[[s]], ssp_labels[[s]]))) %>%
  mutate(panel = factor(panel, levels = names(ssp_colors)))

# present-day z* (1995-2014) over all models: historical run, the same for all SSPs, so each
# model is first averaged over its SSP runs, then the mean is taken across the 5 models
pd_model_maps <- lapply(models, function(m) {
  keys <- grep(paste0("_", m, "$"), names(results), value = TRUE)
  if (length(keys) == 0) return(NULL)
  mean(rast(lapply(results[keys], `[[`, "pd_map")), na.rm = TRUE)
})
pd_all   <- mean(rast(Filter(Negate(is.null), pd_model_maps)), na.rm = TRUE)
d_pd_all <- to_polar_df(pd_all, "pd")

# one scale for all change maps (every SSP, incl. the SSP2-4.5 single map) and the main-text
# figure: mako (blue) from the most negative change to 5 m, so decreases are not shown as 0
zchg_max <- max(c(d_pd_all$value, dmap_df$value), na.rm = TRUE)
zchg_min <- min(c(0, dmap_df$value), na.rm = TRUE)
cat("Range of the present-day and change maps:", round(zchg_min, 2), "to", round(zchg_max, 2),
    "m (colour scale:", round(zchg_min, 2), "-", z_max, "m)\n")
zchg_max <- z_max          # fixed upper end, so that 5 m appears on every colour bar
zchg_min <- floor(zchg_min * 10) / 10   # lower end rounded down to 0.1 m

# one mako gradient from the most negative change to 5 m (no separate colour for decreases;
# negative changes are simply the lightest part of the scale, instead of being squished to 0)
chg_fill_scale <- function(lo = zchg_min, hi = zchg_max) {
  scale_fill_viridis_c(option = "mako", direction = -1, limits = c(lo, hi),
                       breaks = scales::breaks_pretty(n = 6), oob = scales::squish,
                       name = expression(italic(z)^"*" ~ "(m)"))
}
dzstar_scale <- chg_fill_scale()
p_dzstar <- map_plot(dmap_df,
                     dzstar_scale,
                     ncol = 2)
print(p_dzstar)
save_paper(p_dzstar, file.path(extra_dir, "map_zstar_change"), width = 15, height = 12)

# ---- 13d. main-text figure (2 x 2): present-day z* | change in z* for SSP1-2.6, SSP3-7.0, SSP5-8.5 ----
#   (b) present day (1995-2014): historical run, the same for all SSPs, so each model is
#       first averaged over its SSP runs, then the mean is taken across the 5 models
#   (c)-(e) change map_period minus present day, multi-model mean (as dmap_df)
#   panel labels (b)-(e), because the time series is panel (a) of the same figure (13e);
#   latitude/longitude labels in the present-day map (AGU: maps must show lat/lon)
#   SSP2-4.5 change map: single file (zstar_change_SSP2_4_5 in single/, from section 15)
#   saved twice: large (15 x 12 cm) and small (7.5 x 7.5 cm, e.g. next to the time series)
main_change_ssps <- c("126", "370", "585")

d_main_chg <- lapply(main_change_ssps, function(s) dmap_df %>% filter(panel == ssp_labels[[s]]))

# colour scales of the main-text maps:
#   present day (b): absolute z*, its own scale (cividis, 0 to pd_zmax = 98th percentile of the
#                    map; the deepest 2 % of cells are shown in the darkest colour)
#   changes (c)-(e): change in z*, identical to the change maps (dzstar_scale, mako)
# set main_same_scale <- TRUE for the old version with one shared scale for all four maps
main_same_scale <- FALSE
main_scale <- chg_fill_scale()
pd_cap_q <- 0.98                                                              # upper end of the scale
pd_zmax  <- min(z_max, ceiling(quantile(d_pd_all$value, pd_cap_q, na.rm = TRUE) * 10) / 10)   # rounded up to 0.1 m
cat(sprintf("Present-day map (b): colour scale 0-%.1f m (%.0fth percentile); %.1f %% of the cells are deeper\n",
            pd_zmax, 100 * pd_cap_q, 100 * mean(d_pd_all$value > pd_zmax, na.rm = TRUE)))
pd_scale <- scale_fill_viridis_c(option = "cividis", direction = -1, limits = c(0, pd_zmax),
                                 breaks = scales::breaks_pretty(n = 5), oob = scales::squish,
                                 name = expression(italic(z)^"*" ~ "(m)"))
chg_main_scale <- scale_fill_viridis_c(option = "mako", direction = -1, limits = c(zchg_min, zchg_max),
                                       breaks = scales::breaks_pretty(n = 6), oob = scales::squish,
                                       name = expression("Change in" ~ italic(z)^"*" ~ "(m)"))
pd_fill_main  <- if (main_same_scale) main_scale else pd_scale
chg_fill_main <- if (main_same_scale) main_scale else chg_main_scale
# latitude/longitude labels on the present-day map (b): bold and colour (e.g. "white" on dark maps)
latlon_bold   <- TRUE
latlon_colour <- "grey20"
latlon_box    <- TRUE      # labels on a semi-transparent white box, readable on dark and light colours
# settings per figure size
main_versions <- list(
  large = list(size = c(15, 12), strip = 7, tag = 7, leg_title = 7, leg_text = 6,
               legend = "right", key_w = 0.2, key_h = 0.8, latlon_size = 1.8,
               pd_title  = paste0("Present day (", pd_period[1], "\u2013", pd_period[2], ")"),
               chg_title = function(s) paste(ssp_labels[[s]], "anomaly")),
  small = list(size = c(7.5, 7.5), strip = 5, tag = 5.5, leg_title = 5, leg_text = 4.5,
               legend = "bottom", key_w = 1, key_h = 0.15, latlon_size = 1.2,
               pd_title  = paste0(pd_period[1], "\u2013", pd_period[2]),
               chg_title = function(s) ssp_labels[[s]]),
  # maps of Figure 2 (section 13e): as "small", with larger text (>= 6 pt) for the printed size
  #   legend on the right, so the maps use the full height of the figure
  fig2  = list(size = c(8.25, 7), strip = fig2_pt[["map_title"]], tag = fig2_pt[["tag"]],
               leg_title = fig2_pt[["cbar_title"]], leg_text = fig2_pt[["cbar_text"]],
               legend = "right", key_w = 0.2, key_h = 0.45, latlon_size = 1.6,  # colour bar length = 5 x key_h (cm); two bars
               pd_title  = paste0(pd_period[1], "\u2013", pd_period[2]),
               chg_title = function(s) ssp_labels[[s]])
)

# the four map panels; the present-day map also gets latitude/longitude labels
make_map_panels <- function(v, pd_fill = pd_fill_main, chg_fill = chg_fill_main) {
  one_map <- function(d, title, fill_scale) {
    # single panel each; panel labels come from the patchwork tags (b), (c), ...
    map_plot(d %>% mutate(panel = title), fill_scale, ncol = 1, number = FALSE) +
      theme(legend.position   = v$legend,
            legend.key.width  = unit(v$key_w, "cm"),
            legend.key.height = unit(v$key_h, "cm"),
            legend.title      = element_text(size = v$leg_title, vjust = if (v$legend == "bottom") 1 else 0.5),
            legend.text       = element_text(size = v$leg_text),
            strip.text        = element_text(size = v$strip, face = "bold", margin = margin(0, 0, 0.5, 0))) +
      # bottom legend: title above the bar, so it is not cut off at the left edge
      (if (v$legend == "bottom") guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5)) else NULL)
  }
  p_pd  <- one_map(d_pd_all, v$pd_title, pd_fill) +
    latlon_labels(polar_crs, size = v$latlon_size, bold = latlon_bold, colour = latlon_colour,
                  box = latlon_box)
  p_chg <- Map(function(d, s) one_map(d, v$chg_title(s), chg_fill), d_main_chg, main_change_ssps)
  list(pd = p_pd, chg = p_chg)
}

# the four maps in one row (stacked Figure 2); the two colour bars side by side on the right,
# short enough for the height of one map row
map_row <- function(v) {
  p <- make_map_panels(v)
  (p$pd | p$chg[[1]] | p$chg[[2]] | p$chg[[3]]) +
    plot_layout(guides = "collect") &
    theme(legend.position   = "right",
          legend.box        = "horizontal",
          legend.key.height = unit(0.55, "cm"),           # colour bar length = 5 x 0.55 cm
          legend.spacing.x  = unit(1, "mm"),
          legend.title      = element_text(size = v$leg_title, margin = margin(b = 2)))
}

# 2 x 2 grid of the four maps; legends collected (two colour bars, stacked, if the scales differ)
map_grid <- function(v) {
  p <- make_map_panels(v)
  (p$pd | p$chg[[1]]) / (p$chg[[2]] | p$chg[[3]]) +
    plot_layout(guides = "collect") &
    theme(legend.position  = v$legend,
          legend.box       = "vertical",
          legend.spacing.y = unit(1.5, "mm"))
}

# maps only, labelled (b)-(e) (panel (a) = time series, if the figure is assembled elsewhere)
make_main_maps <- function(v) {
  map_grid(v) +
    plot_annotation(tag_levels = panel_tags(4, from = 2)) &
    theme(plot.tag = element_text(size = v$tag, face = "bold"))
}

for (nm in c("large", "small")) {
  v <- main_versions[[nm]]
  p_main_maps <- make_main_maps(v)
  print(p_main_maps)
  save_paper(p_main_maps, file.path(extra_dir, paste0("map_zstar_main_pd_change_", nm)),
             width = v$size[1], height = v$size[2])
}

# ---- 13e. Figure 2 as one file (AGU revision: one file per figure) ----
#   (a) time series (multi-model mean + min-max range, section 8b) | (b)-(e) maps (fig2 version)
#   size: fig2_size_cm (section 1), half a page incl. caption
fig2_ts <- ALD_plot_range +
  guides(colour = guide_legend(nrow = 2)) +                   # SSP legend on two rows (narrow panel)
  theme(axis.text   = element_text(size = fig2_pt[["axis_text"]]),
        axis.title  = element_text(size = fig2_pt[["axis_title"]]),
        legend.text = element_text(size = fig2_pt[["legend"]]),
        legend.key.size = unit(0.3, "cm"),
        legend.margin = margin(0, 0, 0, 0))
# the map block is wrapped, so its colour bars stay next to the maps and its tags run (b)-(e)
if (fig2_layout == "stacked") {
  v2 <- main_versions$fig2
  fig2_maps <- wrap_elements(full = map_row(v2) +
                               plot_annotation(tag_levels = panel_tags(4, from = 2)) &
                               theme(plot.tag = element_text(size = v2$tag, face = "bold")))
  # flatter time series: y-axis title on two lines, SSP legend on the right
  fig2_ts_stacked <- fig2_ts +
    labs(y = expression(atop("Change in", italic(z)^"*" ~ "(m)"))) +
    theme(legend.position = "right")
  fig2 <- fig2_ts_stacked / fig2_maps +
    plot_layout(heights = c(1, 1.05)) +
    plot_annotation(tag_levels = list(c("(a)", ""))) &
    theme(plot.tag = element_text(size = fig2_pt[["tag"]], face = "bold"))
} else {
  fig2_maps <- wrap_elements(full = make_main_maps(main_versions$fig2))
  fig2 <- (fig2_ts | fig2_maps) +
    plot_layout(widths = fig2_widths) +                       # set in section 1
    plot_annotation(tag_levels = list(c("(a)", ""))) &       # (b)-(e) come from make_main_maps()
    theme(plot.tag = element_text(size = fig2_pt[["tag"]], face = "bold"))
}
print(fig2)
save_paper(fig2, file.path(fig_main_dir, "Fig2_zstar"),
           width = fig2_size_cm[["width"]], height = fig2_size_cm[["height"]], png = TRUE)

# numbers for the caption / text: present-day z* (area-weighted pan-Arctic mean)
cat("\nPresent-day z* (", pd_period[1], "-", pd_period[2], "), all models: ",
    sprintf("%.2f m", global(pd_all * cellSize(pd_all, mask = TRUE, unit = "km"), "sum", na.rm = TRUE)[1, 1] /
              global(cellSize(pd_all, mask = TRUE, unit = "km"), "sum", na.rm = TRUE)[1, 1]), "\n", sep = "")


# =========================================================
# 14. NUMBERS FOR THE MAPS (area-weighted pan-Arctic means)
# =========================================================
area_mean <- function(r) {
  w <- cellSize(r, mask = TRUE, unit = "km")
  global(r * w, "sum", na.rm = TRUE)[1, 1] / global(w, "sum", na.rm = TRUE)[1, 1]
}
area_share <- function(cond, ref) {
  w <- cellSize(ref, mask = TRUE, unit = "km")
  100 * global(ifel(cond, w, 0), "sum", na.rm = TRUE)[1, 1] / global(w, "sum", na.rm = TRUE)[1, 1]
}

# present day: one value for all SSPs (each model averaged over its SSP runs), mean [min, max] across models
pd_model_vals <- sapply(Filter(Negate(is.null), pd_model_maps), area_mean)
cat("\n(4) Present-day z* (1995-2014, bias-corrected), pan-Arctic mean, all SSPs:",
    fmt_range(pd_model_vals, unit = "m"), sprintf("(n = %d models)\n", length(pd_model_vals)))
cat("    (ESA CCI:", sprintf("%.2f m", area_mean(terra::clamp(ALD_ESA_REF_mean, 0, z_max, values = TRUE))), ")\n")

zstar_fu <- bind_rows(lapply(names(results), function(key) {
  r <- results[[key]]$fu_map
  data.frame(SSP   = ssp_labels[[sub("_.*", "", key)]],
             Model = model_labels[[sub("^[0-9]+_", "", key)]],
             zstar_mean   = area_mean(r),
             pct_at_5m    = area_share(r >= z_max - 1e-6, r),
             pct_deeper_3m = area_share(r > 3, r))
}))

zstar_fu_summary <- zstar_fu %>%
  group_by(SSP) %>%
  summarise(n_models      = n(),
            zstar_text    = fmt_range(zstar_mean, unit = "m"),
            pct_at_5m     = fmt_range(pct_at_5m, digits = 1, unit = "%"),
            pct_deeper_3m = fmt_range(pct_deeper_3m, digits = 1, unit = "%"),
            .groups = "drop") %>%
  mutate(SSP = factor(SSP, levels = names(ssp_colors))) %>%
  arrange(SSP)

cat("\n(5) z*,", map_label, "(bias-corrected, capped at 5 m), mean [min, max] across models:\n")
print(zstar_fu_summary, width = Inf)

# numbers for the text that are only printed above, in one table (mean [min, max] across models)
numbers_text <- data.frame(
  quantity = c("hist_change_1850_1900_to_1995_2014_m", "hist_rate_cm_per_decade",
               "present_day_zstar_1995_2014_m", "bias_model_minus_ESA_2000_2020_m"),
  text = c(fmt_range(hist_change$delta, unit = "m"),
           fmt_range(100 * hist_change$delta / decades_PI_PD, digits = 1, unit = "cm per decade"),
           fmt_range(pd_model_vals, unit = "m"),
           fmt_range(bias_per_model$bias, unit = "m")))
print(numbers_text)
write.csv(numbers_text, file.path(csv_dir, "ALD_numbers_for_text.csv"), row.names = FALSE)

write.csv(zstar_fu, file.path(csv_dir, "ALD_map_period_per_model.csv"), row.names = FALSE)
write.csv(bias_df, file.path(csv_dir, "ALD_bias_per_model_and_SSP.csv"), row.names = FALSE)


# =========================================================
# 15. EVERY MAP AS ITS OWN FILE (8.5 x 6 cm), for arranging the figures later
#     files in <extra_dir>/single/; each map keeps the colour scale of its group,
#     so maps of the same group can be combined directly
# =========================================================
single_dir <- file.path(extra_dir, "single")
dir.create(single_dir, recursive = TRUE, showWarnings = FALSE)

save_single_maps <- function(d, fill_scale, prefix) {
  for (pn in levels(droplevels(factor(d$panel)))) {
    p1 <- map_plot(d %>% filter(panel == pn), fill_scale, ncol = 1)
    fname <- paste0(prefix, "_", gsub("[^A-Za-z0-9]+", "_", pn))
    save_paper(p1, file.path(single_dir, fname), width = 8.5, height = 6)
    cat("saved", fname, "\n")
  }
}

save_single_maps(zmap_df,    zstar_scale, "zstar")            # present day + each SSP (map_period)
save_single_maps(dmap_df,    dzstar_scale, "zstar_change")     # change per SSP (incl. SSP2-4.5)

# present-day z* (1995-2014), all models and SSPs (as panel i of the main figure), 8.5 x 6 cm
#   absolute z*, on the 0-5 m scale of the other absolute z* maps (zstar_scale)
pd_title <- paste0(pd_period[1], "\u2013", pd_period[2])
p_pd_single <- map_plot(d_pd_all %>% mutate(panel = pd_title), pd_fill_main, ncol = 1, number = FALSE)   # as panel (b) of Figure 2
save_paper(p_pd_single, file.path(single_dir, "zstar_present_day"), width = 8.5, height = 6)
print(p_pd_single)
# ---- 15b. supplementary figure as one file: (a) present-day z* | (b) change in z* under SSP2-4.5 ----
#   same colour scales as Figure 2: (a) as panel (b) of Figure 2 (cividis, capped at pd_zmax),
#   (b) as panels (c)-(e) of Figure 2 (mako); lat/lon labels in (a)
supp_map <- function(d, title, fill_scale) {
  map_plot(d %>% mutate(panel = title), fill_scale, ncol = 1, number = FALSE) +
    theme(legend.position   = "right",
          legend.key.width  = unit(0.2, "cm"),
          legend.key.height = unit(0.7, "cm"),                  # colour bar 3.5 cm
          legend.title      = element_text(size = 6),
          legend.text       = element_text(size = 5.5),
          strip.text        = element_text(size = 6.5, face = "bold", margin = margin(0, 0, 0.5, 0)))
}
p_s_pd  <- supp_map(d_pd_all, pd_title, pd_fill_main) +
  latlon_labels(polar_crs, size = 1.8, bold = latlon_bold, colour = latlon_colour, box = latlon_box)
p_s_245 <- supp_map(dmap_df %>% filter(panel == ssp_labels[["245"]]), ssp_labels[["245"]], chg_fill_main)
figS_pd_245 <- (p_s_pd | p_s_245) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 7, face = "bold"))
print(figS_pd_245)
save_paper(figS_pd_245, file.path(fig_supp_dir, "FigS_zstar_pd_SSP245"), width = 16.5, height = 6.5, png = TRUE)

save_single_maps(bias_all,   bias_scale,  "bias_SSP")          # bias, multi-model mean per SSP
save_single_maps(bias_model,
                 scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                                      limits = c(-max_abs_bias_m, max_abs_bias_m),
                                      name = "Bias in z* (m)"),
                 "bias_model")                                # bias per model



# =========================================================
# 16. SIMULATED z* TREND 2000-2024 (comparison with observed active-layer deepening)
#     linear trend of the area-weighted pan-Arctic mean z* per model and SSP;
#     2000-2024 is mostly historical: one value for all SSPs (each model averaged over its SSPs)
# =========================================================
run_trend <- !use_cache || write_corr   # reads all ALD_corr files again; skipped in plotting-only runs
if (run_trend) {
  trend_period <- c(2000, 2024)
  
  trend_df <- list()
  for (s in ssps) for (m in models) {
    fc <- corr_file(s, m)
    if (!file.exists(fc)) next
    r <- crop(rast(fc), ext(N_domain))
    y <- as.integer(format(time(r), "%Y"))
    r <- r[[y >= trend_period[1] & y <= trend_period[2]]]
    y <- y[y >= trend_period[1] & y <= trend_period[2]]
    r <- mask(resample(r, N_domain, method = "near"), N_domain)
    z <- global(r, "mean", weights = cellSize(r[[1]], unit = "m"), na.rm = TRUE)[, 1]   # area-weighted mean z*, m
    trend_df[[length(trend_df) + 1]] <- data.frame(SSP = ssp_labels[[s]], Model = model_labels[[m]],
                                                   trend_cm_yr = 100 * coef(lm(z ~ y))[2])
  }
  trend_df <- bind_rows(trend_df)
  
  trend_pooled <- trend_df %>% group_by(Model) %>% summarise(trend = mean(trend_cm_yr), .groups = "drop")
  cat("\n(6) Simulated z* trend", trend_period[1], "-", trend_period[2], "(all SSPs):",
      fmt_range(trend_pooled$trend, unit = "cm yr-1"), "\n")
  trend_df %>% group_by(SSP) %>% summarise(trend_cm_yr = fmt_range(trend_cm_yr), .groups = "drop") %>% print()
  
  write.csv(trend_df, file.path(csv_dir, "ALD_trend_2000_2024_per_model.csv"), row.names = FALSE)
}   # end if (run_trend)