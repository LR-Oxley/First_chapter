# ============================================================
# analysis_csv_models.R
#
# Pan-Arctic time series from the diagnostics CSVs of the mineralisation model
# (fast: no rasters read), one run per CMIP6 model and SSP: figures for the
# paper and the numbers for the results text.
#
# Every quantity is computed per model first; figures show the multi-model mean
# with the min-max range across models, the text gives mean [min, max].
# All time series are shown relative to the present day (1995-2014).
#
# Input, per SSP and model:
#   <main_runs_dir>/<model>_2perc_baseline/arctic_monthly_diagnostics_w_temp<ssp>_1850_2100.csv
#   SSP1-2.6, SSP2-4.5: Nor, MRI, MIROC6, FGOALS
#   SSP3-7.0, SSP5-8.5: Nor, MRI, MIROC6, FGOALS, E3SM
#   analysis/N_inorg_change_maps/Fig4_map_data.rds   map data, written by N_inorg_change_maps.R
#                                                     (run that script first)
#
# Figures (PDF + PNG, saved at their printed size):
#   main text (graphs/main_text)
#     Fig4_Ninorg_with_maps_anomaly       (a) cumulative N_inorg, (b) N_inorg per m2,
#                                         (c) present-day map, (d)-(f) change maps
#   supplement (graphs/supplementary)
#     FigS_Ninorg_pd_SSP245               (a) present-day map, (b) change under SSP2-4.5
#     FigS_Ninorg_components_per_m2_anomaly  (a) N_min, (b) N_thaw,inorg per m2
#     FigS_Nthaw_inorg_per_m2_models_by_SSP_anomaly  N_thaw,inorg per model, one panel per SSP
#     FigS_Nthaw_org_anomaly              change in the thawed organic N pool
#     FigS_xi_env_anomaly                 (a) xi_env time series, (b) seasonal cycle
#   (Fig_temp_attribution_timeseries_annual is made by its own script)
#
# Tables (csv, in analysis/analysis_csv_models): annual values per model, the plotted series,
# numbers for the text, bookkeeping check.
#
# Steps:
#   1. settings
#   2. read the CSVs        3. monthly -> annual     4. cumulative sums
#   5. anomaly + 20-yr running mean per model; mean, min, max across models
#   6. plotting functions   7. figures
#   8. numbers for the results text
#   9. bookkeeping check per model
#  10. mineralisation rates (xi_env, k_base * xi_env, effective rate)
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(patchwork)
source("R_scripts/config.R")
source("R_scripts/plot_style.R")       # ssp_colors, theme_paper(), plot_diag(), save_paper()


# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------
base_dir <- main_runs_dir
run_dir  <- function(m) file.path(base_dir, paste0(m, "_2perc_baseline"))

out_dir <- analysis_folder("analysis_csv_models")   # tables: analysis/analysis_csv_models
# figures: main text -> fig_main_dir, supplement -> fig_supp_dir (config.R)

csv_fmt <- "arctic_monthly_diagnostics_w_temp%s_1850_2100.csv"   # %s = SSP code

ssps <- c("126", "245", "370", "585")
ssp_labels <- c("126" = "SSP1-2.6", "245" = "SSP2-4.5",
                "370" = "SSP3-7.0", "585" = "SSP5-8.5")

models_per_ssp <- list(
  "126" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "245" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "370" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM"),
  "585" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM")
)
model_labels <- c(Nor = "NorESM2-LM", MRI = "MRI-ESM2-0", MIROC6 = "MIROC6",
                  FGOALS = "FGOALS-f3-L", E3SM = "E3SM-1-0")
# model colours: Tol high contrast + light blue + black (all colour-vision types)
model_cols <- c("NorESM2-LM" = "#004488", "MRI-ESM2-0" = "#DDAA33", "MIROC6" = "#BB5566",
                "FGOALS-f3-L" = "#66CCEE", "E3SM-1-0" = "#000000")

require_complete <- TRUE                # TRUE: only SSPs for which all models have finished
last_year <- 2099

# all figures relative to the present day (last 20 years of the historical run)
ref_start <- 1995
ref_end   <- 2014
ref_tag   <- "anomaly"                  # file-name part of the figures

# model parameters (as in 4D_min_models.R), used in the checks of sections 9-10
f_inorg <- 0.01                         # pre-thaw inorganic fraction of N_thaw
k_base  <- 0.02                         # baseline mineralisation rate (yr-1)

# CSV columns (Methods notation, written by 4D_min_models.R)
#   how: sum = sum of 12 months; first = yearly value repeated each month; mean = mean of the months
csv_vars <- tribble(
  ~col,                           ~kind,   ~how,
  "N_min_pg_monthly",             "flux",  "sum",     # mineralised N, Pg N month-1
  "N_inorg_pg_monthly",           "flux",  "sum",     # total inorganic N
  "N_thaw_inorg_pg_monthly",      "flux",  "sum",     # pre-thaw inorganic N
  "N_thaw_pg",                    "flux",  "first",   # annual change in thawed N, Pg N yr-1
  "N_thaw_org_pg",                "stock", "first",   # thawed organic N pool, Pg N
  "xi_env_pool_weighted_mean",    "rate",  "mean",    # environmental modifier, pool-weighted
  "xi_env_depth_unweighted_mean", "rate",  "mean"     # environmental modifier, 0-5 m unweighted
)
# CSVs from earlier runs of 4D_min_models.R use the old column names; renamed on reading
legacy_cols <- c(mineralised_pg_monthly      = "N_min_pg_monthly",
                 total_inorg_pg_monthly      = "N_inorg_pg_monthly",
                 pre_thaw_inorg_available    = "N_thaw_inorg_pg_monthly",
                 inorg_rapid_available       = "N_thaw_inorg_pg_monthly",
                 inorg_pre_thaw_N            = "N_thaw_inorg_pg_monthly",
                 thawed_N_annual_change_pg   = "N_thaw_pg",
                 organic_pool_remaining_pg   = "N_thaw_org_pg",
                 k_env_pool_weighted_mean    = "xi_env_pool_weighted_mean",
                 k_env_depth_unweighted_mean = "xi_env_depth_unweighted_mean")

# seasonal cycle of xi_env (FigS_xi_env, panel b)
seasonal_periods <- tribble(
  ~period,                      ~start, ~end,
  "Preindustrial (1850-1900)",  1850,   1900,
  "Present day (1995-2014)",    1995,   2014,
  "End of century (2080-2099)", 2080,   2099
)
period_colours <- c("steelblue", "#F39C12", "firebrick")
xi_seasonal_range <- FALSE              # TRUE: seasonal cycle with the min-max range across models

# pan-Arctic mean per m2: domain = land cells of a thaw-script output file
domain_file    <- file.path(thaw_data_dir, "arctic_total_thawed_126_60N_Nor.nc")
domain_area_m2 <- NULL                  # or a number to skip reading the raster

# maps (from N_inorg_change_maps.R)
fig4_map_file <- file.path(analysis_dir, "N_inorg_change_maps", "Fig4_map_data.rds")
latlon_bold   <- TRUE                   # latitude/longitude labels on the present-day maps
latlon_colour <- "grey20"
latlon_box    <- TRUE

# figure sizes (cm) and text sizes (pt at the printed size; nothing below 5 pt)
size_fig4   <- c(16.5, 10)
size_pair   <- c(16.5, 6.5)             # two panels side by side
size_xi     <- c(16.5, 7)
size_facets <- c(16.5, 11)              # one panel per SSP
size_single <- c(8.5, 6.5)
paper_pt <- c(axis_title = 7, axis_text = 6, legend = 5, map_title = 5.5, cbar_title = 5,
              cbar_text = 5, tag = 6)

# helpers: spread across models, mean [min, max] text
sd_models  <- function(x) { x <- x[is.finite(x)]; n <- length(x)
if (n < 2) NA_real_ else sqrt(sum((x - mean(x))^2) / n) }   # population SD
min_models <- function(x) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else min(x) }
max_models <- function(x) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else max(x) }
fmt_range  <- function(x, digits = 2, unit = "") {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_character_)
  f <- paste0("%.", digits, "f")
  s <- if (length(x) < 2) sprintf(f, mean(x)) else
    sprintf(paste0(f, " [", f, ", ", f, "]"), mean(x), min(x), max(x))
  if (nzchar(unit)) paste(s, unit) else s
}


# ------------------------------------------------------------
# 2. Read the CSVs
# ------------------------------------------------------------
read_diag <- function(m, s) {
  f <- file.path(run_dir(m), sprintf(csv_fmt, s))
  if (!file.exists(f)) { message("Not (yet) available: ", f); return(NULL) }
  df <- read_csv(f, show_col_types = FALSE) %>% filter(Year <= last_year)
  for (old in intersect(names(legacy_cols), names(df))) {
    if (!legacy_cols[[old]] %in% names(df)) names(df)[names(df) == old] <- legacy_cols[[old]]
  }
  df
}


# ------------------------------------------------------------
# 3. Monthly rows -> one value per year and variable
# ------------------------------------------------------------
to_annual <- function(df) {
  out <- list()
  for (k in seq_len(nrow(csv_vars))) {
    col <- csv_vars$col[k]; how <- csv_vars$how[k]
    if (!col %in% names(df)) { warning("Column not in CSV: ", col); next }
    out[[length(out) + 1]] <- df %>%
      group_by(Year) %>%
      summarise(value = switch(how,
                               sum   = sum(.data[[col]], na.rm = TRUE),
                               first = first(.data[[col]]),
                               mean  = mean(.data[[col]], na.rm = TRUE)),
                .groups = "drop") %>%
      mutate(var = col)
  }
  bind_rows(out)
}

rows <- list(); monthly_rows <- list()
for (s in ssps) for (m in models_per_ssp[[s]]) {
  raw <- read_diag(m, s)
  if (is.null(raw)) next
  cat("Read", ssp_labels[[s]], model_labels[[m]], "\n")
  monthly_rows[[length(monthly_rows) + 1]] <- raw %>% mutate(SSP = ssp_labels[[s]], Model = model_labels[[m]])
  rows[[length(rows) + 1]] <- to_annual(raw) %>% mutate(SSP = ssp_labels[[s]], Model = model_labels[[m]])
}

annual <- bind_rows(rows) %>%
  left_join(csv_vars %>% select(var = col, kind), by = "var")

# which SSPs are complete?
n_found <- annual %>% distinct(SSP, Model) %>% count(SSP, name = "n_found") %>%
  mutate(n_expected = sapply(models_per_ssp, length)[match(SSP, ssp_labels)])
cat("\nModels per SSP:\n"); print(n_found)

if (require_complete) {
  keep_ssp <- n_found$SSP[n_found$n_found == n_found$n_expected]
  if (length(keep_ssp) == 0) stop("No SSP has all models finished yet.")
  if (length(keep_ssp) < nrow(n_found)) cat("Using only complete SSPs:", keep_ssp, "\n")
  annual       <- annual %>% filter(SSP %in% keep_ssp)
  monthly_rows <- Filter(function(d) d$SSP[1] %in% keep_ssp, monthly_rows)
}


# ------------------------------------------------------------
# 4. Cumulative sums of the fluxes, per model (Pg N)
# ------------------------------------------------------------
cumulative <- annual %>%
  filter(kind == "flux") %>%
  group_by(Model, SSP, var) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(value = cumsum(replace_na(value, 0)),
         var   = paste0(var, "_cumulative"),
         kind  = "cumulative") %>%
  ungroup()
annual <- bind_rows(annual, cumulative)

write_csv(annual, file.path(out_dir, "pan_arctic_annual_per_model.csv"))


# ------------------------------------------------------------
# 5. Relative to the present day, 20-yr running mean per model;
#    then mean, SD, min and max across models
# ------------------------------------------------------------
series_models <- annual %>%
  group_by(Model, SSP, var) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(ref_mean = mean(value[Year >= ref_start & Year <= ref_end], na.rm = TRUE),
         y        = value - ref_mean,
         y_20     = zoo::rollapply(y, 20, mean, align = "center", fill = NA)) %>%
  ungroup()

series <- series_models %>%
  group_by(SSP, var, kind, Year) %>%
  summarise(n_models = n(),
            y_sd     = sd_models(y),
            y        = mean(y, na.rm = TRUE),
            y_20_sd  = sd_models(y_20),
            y_20_min = min_models(y_20),
            y_20_max = max_models(y_20),
            y_20     = mean(y_20),                      # NA where the running mean is undefined
            .groups  = "drop") %>%
  mutate(SSP = factor(SSP, levels = unname(ssp_labels)))

write_csv(series, file.path(out_dir, "pan_arctic_series_anomaly.csv"))

# domain area, for the values per m2
if (is.null(domain_area_m2)) {
  r_dom <- terra::crop(terra::rast(domain_file), terra::ext(-179.95, 179.95, 60, 90))
  land  <- !is.na(r_dom[[terra::nlyr(r_dom)]])
  domain_area_m2 <- terra::global(terra::mask(terra::cellSize(r_dom[[1]], unit = "m"), land, maskvalues = 0),
                                  "sum", na.rm = TRUE)[1, 1]
}
cat("Domain area used for pan-Arctic means [10^6 km2]:", round(domain_area_m2 / 1e12, 3), "\n")
pg_to_gm2 <- 1e15 / domain_area_m2            # Pg N -> g N m-2

write_csv(series %>% filter(kind %in% c("flux", "cumulative")) %>%
            mutate(across(c(y, y_sd, y_20, y_20_sd, y_20_min, y_20_max), ~ .x * pg_to_gm2)),
          file.path(out_dir, "pan_arctic_mean_per_m2_anomaly.csv"))


# ------------------------------------------------------------
# 6. Plotting functions
# ------------------------------------------------------------
# axis labels (Methods notation)
lab_rate_m2 <- function(sym) bquote(.(sym) ~ "[g N" ~ m^-2 ~ yr^-1 * "]")
labels_y <- list(
  N_inorg_cum   = quote(N[inorg*","*cum] ~ "[Pg N]"),
  N_inorg_m2    = lab_rate_m2(quote(N[inorg])),
  N_min_m2      = lab_rate_m2(quote(N[min])),
  N_thaw_inorg_m2 = lab_rate_m2(quote(N[thaw*","*inorg])),
  N_thaw_org    = quote(N[thaw*","*org] ~ "[Pg N]"),
  xi_env        = quote(xi[env] ~ "[-]")
)
no_annual_line <- c("N_thaw_inorg_pg_monthly")    # only the running mean is drawn

# text sizes of the printed figures
paper_text <- theme(axis.text       = element_text(size = paper_pt[["axis_text"]]),
                    axis.title      = element_text(size = paper_pt[["axis_title"]]),
                    legend.text     = element_text(size = paper_pt[["legend"]]),
                    legend.key.size = unit(0.3, "cm"))

# multi-model mean (thin: annual, thick: 20-yr running mean) + min-max range across models
#   v = variable, sc = unit factor (1 or pg_to_gm2), ylab = axis label
minmax_plot <- function(v, sc, ylab) {
  dm <- series_models %>% filter(var == v) %>%
    mutate(y_20 = y_20 * sc, SSP = factor(SSP, levels = unname(ssp_labels)))
  d_mean <- series %>% filter(var == v) %>%
    mutate(across(c(y, y_sd, y_20, y_20_sd, y_20_min, y_20_max), ~ .x * sc))
  rng_hist <- dm %>% filter(Year <= ref_end, is.finite(y_20)) %>%     # one grey band over all SSPs
    group_by(Year) %>% summarise(ymin = min(y_20), ymax = max(y_20), .groups = "drop")
  rng_fut  <- dm %>% filter(Year > ref_end, is.finite(y_20)) %>%
    group_by(SSP, Year) %>% summarise(ymin = min(y_20), ymax = max(y_20), .groups = "drop")
  
  p <- plot_diag(d_mean, yvar = "y", ylab = ylab, running_var = "y_20",
                 show_raw = !(v %in% no_annual_line), zero = TRUE) +
    geom_ribbon(data = rng_hist, inherit.aes = FALSE,
                aes(x = Year, ymin = ymin, ymax = ymax), fill = "grey40", alpha = 0.2) +
    geom_ribbon(data = rng_fut, inherit.aes = FALSE,
                aes(x = Year, ymin = ymin, ymax = ymax, fill = SSP, group = SSP), alpha = 0.2)
  n_l <- length(p$layers)                            # ribbons to the back, lines on top
  p$layers <- p$layers[c((n_l - 1):n_l, 1:(n_l - 2))]
  p + paper_text
}

# individual models, one panel per SSP: (a)-(d); band = min-max across the models of the SSP
models_by_ssp_plot <- function(v, sc, ylab) {
  dm <- series_models %>% filter(var == v) %>%
    mutate(y = y * sc, y_20 = y_20 * sc,
           SSP   = factor(SSP, levels = unname(ssp_labels)),
           panel = factor(paste0("(", letters[as.integer(droplevels(SSP))], ") ", SSP)))
  env <- dm %>% filter(is.finite(y_20)) %>%
    group_by(SSP, panel, Year) %>% summarise(ymin = min(y_20), ymax = max(y_20), .groups = "drop")
  
  ggplot(dm, aes(x = Year)) +
    geom_ribbon(data = env, inherit.aes = FALSE,
                aes(x = Year, ymin = ymin, ymax = ymax, fill = SSP), alpha = 0.15) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = ref_end + 0.5, linetype = "dashed", linewidth = 0.3) +
    { if (!(v %in% no_annual_line)) geom_line(aes(y = y, colour = Model), linewidth = 0.15, alpha = 0.7) } +
    geom_line(aes(y = y_20, colour = Model), linewidth = 0.3, na.rm = TRUE) +
    scale_colour_manual(values = model_cols, breaks = names(model_cols), name = NULL) +
    scale_fill_manual(values = ssp_colors, guide = "none") +
    scale_x_continuous(limits = c(1850, 2100), breaks = seq(1900, 2100, 50)) +
    facet_wrap(~ panel, ncol = 2) +
    labs(x = "Year", y = ylab) +
    theme_paper() + paper_text +
    theme(legend.position = "bottom",
          strip.text      = element_text(size = 6, face = "bold"),
          panel.spacing   = unit(0.4, "cm"),
          plot.background = element_rect(fill = "white", colour = NA)) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.8)))
}

# two time-series panels side by side, one shared SSP legend below, tags (a), (b)
#   (legend taken from p1 only: the legends differ slightly if p2 has no annual lines)
ts_pair <- function(p1, p2) {
  (p1 | p2 + guides(colour = "none", fill = "none")) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = panel_tags(2)) &
    theme(plot.tag = element_text(size = paper_pt[["tag"]], face = "bold"),
          legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
}

# seasonal cycle of xi_env per period, one panel per SSP (titles without letters:
# the letters (a), (b) belong to the whole figure); per model first, then mean
seasonal_xi_plot <- function(with_range = FALSE) {
  d <- bind_rows(monthly_rows) %>%
    mutate(period = NA_character_)
  for (k in seq_len(nrow(seasonal_periods))) {
    d$period[d$Year >= seasonal_periods$start[k] & d$Year <= seasonal_periods$end[k]] <- seasonal_periods$period[k]
  }
  d <- d %>%
    filter(!is.na(period)) %>%
    group_by(SSP, Model, period, Month) %>%
    summarise(value = mean(xi_env_depth_unweighted_mean, na.rm = TRUE), .groups = "drop") %>%
    group_by(SSP, period, Month) %>%
    summarise(mean = mean(value), lo = min(value), hi = max(value), .groups = "drop") %>%
    mutate(SSP    = factor(SSP, levels = unname(ssp_labels)),
           period = factor(period, levels = seasonal_periods$period))
  write_csv(d, file.path(out_dir, "seasonal_cycle_xi_env.csv"))
  
  cols <- setNames(period_colours, seasonal_periods$period)
  ggplot(d, aes(x = Month, colour = period, fill = period, group = period)) +
    { if (with_range) geom_ribbon(aes(ymin = lo, ymax = hi), colour = NA, alpha = 0.2) } +
    geom_line(aes(y = mean), linewidth = 0.3) +
    geom_point(aes(y = mean), size = 0.5) +
    facet_wrap(~ SSP, ncol = 2) +
    scale_x_continuous(breaks = 1:12, labels = month.abb) +
    scale_colour_manual(values = cols) +
    scale_fill_manual(values = cols) +
    labs(x = "Month", y = labels_y$xi_env, colour = "", fill = "") +
    theme_paper() +
    theme(axis.text   = element_text(size = 5),
          axis.text.x = element_text(size = 5, angle = 45, hjust = 1),
          axis.title  = element_text(size = 6),
          strip.text  = element_text(size = 5.5, face = "bold"),
          legend.text = element_text(size = 5),
          legend.position = "bottom") +
    guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))
}

# save a paper figure (PDF + PNG) in dir (fig_main_dir or fig_supp_dir) and show it
save_fig <- function(p, name, size, dir = fig_supp_dir) {
  print(p)
  save_paper(p, file.path(dir, name), width = size[1], height = size[2], png = TRUE)
  cat("Saved", name, "\n")
}


# ------------------------------------------------------------
# 7. Figures
# ------------------------------------------------------------
# ---- 7a. time-series panels ----
p_inorg_cum <- minmax_plot("N_inorg_pg_monthly_cumulative", 1,        labels_y$N_inorg_cum)
p_inorg_m2  <- minmax_plot("N_inorg_pg_monthly",            pg_to_gm2, labels_y$N_inorg_m2)
p_min_m2    <- minmax_plot("N_min_pg_monthly",              pg_to_gm2, labels_y$N_min_m2)
p_thinorg_m2 <- minmax_plot("N_thaw_inorg_pg_monthly",      pg_to_gm2, labels_y$N_thaw_inorg_m2)
p_org       <- minmax_plot("N_thaw_org_pg",                 1,        labels_y$N_thaw_org)
p_xi        <- minmax_plot("xi_env_depth_unweighted_mean",  1,        labels_y$xi_env)

# ---- 7b. maps (data from N_inorg_change_maps.R) ----
have_maps <- file.exists(fig4_map_file)
if (have_maps) {
  library(sf)
  library(rnaturalearth)
  md <- readRDS(fig4_map_file)
  polar_crs   <- "+proj=stere +lat_0=90 +lat_ts=71 +lon_0=0 +datum=WGS84 +units=m"
  coast_polar <- st_transform(ne_countries(scale = "medium", returnclass = "sf"), crs = polar_crs)
  
  # present day: cividis, capped at the 98th percentile (N_inorg_change_maps.R); changes: inferno
  pd_scale  <- scale_fill_viridis_c(option = "cividis", direction = -1, limits = md$pd_lim,
                                    oob = scales::squish,
                                    name = expression(N[inorg] ~ "(g N m"^-2 * " yr"^-1 * ")"))
  chg_scale <- scale_fill_viridis_c(option = "inferno", direction = -1, limits = md$chg_lim,
                                    oob = scales::squish,
                                    name = expression("Change in" ~ N[inorg] ~ "(g N m"^-2 * " yr"^-1 * ")"))
  
  one_map <- function(d, title, fill_scale) {
    ggplot() +
      geom_raster(data = d %>% mutate(panel = title), aes(x = x, y = y, fill = value)) +
      geom_sf(data = coast_polar, fill = NA, colour = "grey20", linewidth = 0.1) +
      coord_sf(xlim = range(d$x), ylim = range(d$y), crs = polar_crs, expand = FALSE) +
      fill_scale +
      facet_wrap(~ panel) +
      labs(x = NULL, y = NULL) +
      theme_minimal(base_size = 5) +
      theme(plot.background = element_rect(fill = "white", colour = NA),
            panel.grid      = element_line(colour = "grey90", linewidth = 0.1),
            axis.text       = element_blank(),
            axis.ticks      = element_blank(),
            strip.text      = element_text(size = paper_pt[["map_title"]], face = "bold",
                                           margin = margin(0, 0, 0.5, 0)),
            plot.margin     = margin(1, 1, 1, 1))
  }
  pd_title <- paste0(md$pd_period[1], "–", md$pd_period[2])
  pd_map <- function(label_size) {
    one_map(md$d_pd, pd_title, pd_scale) +
      latlon_labels(polar_crs, size = label_size, bold = latlon_bold, colour = latlon_colour, box = latlon_box)
  }
} else {
  message("Maps skipped: ", fig4_map_file, " not found. Run N_inorg_change_maps.R first, ",
          "then this script again (needed for Fig4_Ninorg_with_maps and FigS_Ninorg_pd_SSP245).")
}

# ---- Main text: Figure 4 ----
#   (a) cumulative N_inorg (Pg N) | (b) N_inorg per m2, both relative to 1995-2014
#   (c) present-day map | (d)-(f) change under SSP1-2.6, SSP3-7.0, SSP5-8.5
if (have_maps) {
  fig4_ts <- ts_pair(p_inorg_cum, p_inorg_m2)
  p_chg   <- Map(function(d, nm) one_map(d, nm, chg_scale), md$d_chg, names(md$d_chg))
  maps_row <- (pd_map(1.4) | p_chg[[1]] | p_chg[[2]] | p_chg[[3]]) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = panel_tags(4, from = 3)) &              # (c)-(f)
    theme(plot.tag          = element_text(size = paper_pt[["tag"]], face = "bold"),
          legend.position   = "right",
          legend.box        = "horizontal",                               # colour bars side by side
          legend.key.width  = unit(0.2, "cm"),
          legend.key.height = unit(0.55, "cm"),
          legend.title      = element_text(size = paper_pt[["cbar_title"]], margin = margin(b = 2)),
          legend.text       = element_text(size = paper_pt[["cbar_text"]]),
          legend.spacing.x  = unit(1, "mm"))
  fig4 <- wrap_elements(full = fig4_ts) / wrap_elements(full = maps_row) +
    plot_layout(heights = c(1.5, 1))
  save_fig(fig4, paste0("Fig4_Ninorg_with_maps_", ref_tag), size_fig4, dir = fig_main_dir)
}

# ---- Supplement: (a) present-day map | (b) change under SSP2-4.5 ----
if (have_maps && !is.null(md$d_chg_245)) {
  supp_legend <- theme(legend.position   = "right",
                       legend.key.width  = unit(0.2, "cm"),
                       legend.key.height = unit(0.7, "cm"),
                       legend.title      = element_text(size = 6),
                       legend.text       = element_text(size = 5.5),
                       strip.text        = element_text(size = 6.5, face = "bold", margin = margin(0, 0, 0.5, 0)))
  figS_maps <- (pd_map(1.8) + supp_legend | one_map(md$d_chg_245, "SSP2-4.5", chg_scale) + supp_legend) +
    plot_annotation(tag_levels = panel_tags(2)) &
    theme(plot.tag = element_text(size = 7, face = "bold"))
  save_fig(figS_maps, "FigS_Ninorg_pd_SSP245", size_pair)
} else if (have_maps) {
  message("FigS_Ninorg_pd_SSP245 skipped: the map file has no SSP2-4.5 change; ",
          "run the updated N_inorg_change_maps.R again.")
}

# ---- Supplement: components of N_inorg per m2: (a) N_min | (b) N_thaw,inorg ----
save_fig(ts_pair(p_min_m2, p_thinorg_m2), paste0("FigS_Ninorg_components_per_m2_", ref_tag), size_pair)

# ---- Supplement: N_thaw,inorg per m2 of the individual models, one panel per SSP ----
save_fig(models_by_ssp_plot("N_thaw_inorg_pg_monthly", pg_to_gm2, labels_y$N_thaw_inorg_m2),
         paste0("FigS_Nthaw_inorg_per_m2_models_by_SSP_", ref_tag), size_facets)

# ---- Supplement: change in the thawed organic N pool (Pg N) ----
save_fig(p_org + theme(legend.position = "bottom"),
         paste0("FigS_Nthaw_org_", ref_tag), size_single)

# ---- Supplement: xi_env, (a) time series | (b) seasonal cycle ----
#   xi_env (0-5 m, unweighted) depends only on soil temperature and moisture, which are the
#   same for all models of an SSP, so the min-max band has zero width
figS_xi <- (p_xi | seasonal_xi_plot(xi_seasonal_range)) +
  plot_annotation(tag_levels = panel_tags(2)) &
  theme(plot.tag = element_text(size = paper_pt[["tag"]], face = "bold"))
save_fig(figS_xi, paste0("FigS_xi_env_", ref_tag), size_xi)


# ------------------------------------------------------------
# 8. Numbers for the results text (Tg N, organic pool in Pg N)
#    each computed per model; then mean [min, max] across models
# ------------------------------------------------------------
pd <- c(ref_start, ref_end); pind <- c(1850, 1900); fu <- c(2080, 2099)
in_p <- function(y, p) y >= p[1] & y <= p[2]

calc <- function(varname, fun, scale = 1000) {
  annual %>%
    filter(var == varname) %>%
    group_by(SSP, Model) %>%
    arrange(Year, .by_group = TRUE) %>%
    summarise(value = fun(Year, value * scale), .groups = "drop")
}

quantities <- list(
  N_thaw_inorg_1850_1970_below_today = calc("N_thaw_inorg_pg_monthly", function(y, v) mean(v[in_p(y, pd)]) - mean(v[in_p(y, c(1850, 1970))])),
  N_thaw_inorg_2080_2099_vs_today    = calc("N_thaw_inorg_pg_monthly", function(y, v) mean(v[in_p(y, fu)]) - mean(v[in_p(y, pd)])),
  N_thaw_inorg_cum_2099_vs_today     = calc("N_thaw_inorg_pg_monthly_cumulative", function(y, v) v[y == 2099] - mean(v[in_p(y, pd)])),
  N_thaw_org_2080_2099_vs_today_PgN  = calc("N_thaw_org_pg", function(y, v) mean(v[in_p(y, fu)]) - mean(v[in_p(y, pd)]), scale = 1),
  N_min_present_absolute             = calc("N_min_pg_monthly", function(y, v) mean(v[in_p(y, pd)])),
  N_min_2080_2099_absolute           = calc("N_min_pg_monthly", function(y, v) mean(v[in_p(y, fu)])),
  N_min_historical_increase          = calc("N_min_pg_monthly", function(y, v) mean(v[in_p(y, pd)]) - mean(v[in_p(y, pind)])),
  N_min_2080_2099_vs_today           = calc("N_min_pg_monthly", function(y, v) mean(v[in_p(y, fu)]) - mean(v[in_p(y, pd)])),
  N_inorg_present_absolute           = calc("N_inorg_pg_monthly", function(y, v) mean(v[in_p(y, pd)])),
  N_inorg_2080_2099_absolute         = calc("N_inorg_pg_monthly", function(y, v) mean(v[in_p(y, fu)])),
  N_inorg_cum_2080_2099_vs_today     = calc("N_inorg_pg_monthly_cumulative", function(y, v) mean(v[in_p(y, fu)]) - mean(v[in_p(y, pd)])),
  N_inorg_released_1850_to_2014      = calc("N_inorg_pg_monthly", function(y, v) sum(v[y <= ref_end])),
  N_inorg_cum_2099_vs_today          = calc("N_inorg_pg_monthly_cumulative", function(y, v) v[y == 2099] - mean(v[in_p(y, pd)])),
  N_min_cum_2099_vs_today            = calc("N_min_pg_monthly_cumulative", function(y, v) v[y == 2099] - mean(v[in_p(y, pd)]))
)

numbers_per_model <- bind_rows(quantities, .id = "quantity")
write_csv(numbers_per_model, file.path(out_dir, "numbers_for_text_per_model.csv"))

# present-day / historical quantities: one value for all SSPs
# (each model averaged over its SSP runs, then mean [min, max] across models)
present_quantities <- c("N_thaw_inorg_1850_1970_below_today", "N_min_present_absolute",
                        "N_min_historical_increase", "N_inorg_present_absolute",
                        "N_inorg_released_1850_to_2014")
numbers_per_model <- bind_rows(
  numbers_per_model %>% filter(!quantity %in% present_quantities),
  numbers_per_model %>% filter(quantity %in% present_quantities) %>%
    group_by(quantity, Model) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    mutate(SSP = "All SSPs (historical)")
)

numbers <- numbers_per_model %>%
  group_by(quantity, SSP) %>%
  summarise(n_models = n(), mean = mean(value), min = min(value), max = max(value),
            sd = sd_models(value), text = fmt_range(value), .groups = "drop")

# peak of the N_thaw,inorg release (20-yr mean of the anomaly, after 2015):
# peak year from the multi-model mean; value = mean [min, max] across models in that year
N_thaw_inorg_peak <- annual %>%
  filter(var == "N_thaw_inorg_pg_monthly") %>%
  group_by(SSP, Model) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(anom_Tg = (value - mean(value[in_p(Year, pd)])) * 1000,
         anom_20 = zoo::rollapply(anom_Tg, 20, mean, align = "center", fill = NA)) %>%
  group_by(SSP, Year) %>%
  summarise(mean = mean(anom_20), min = min(anom_20), max = max(anom_20),
            text_val = fmt_range(anom_20), .groups = "drop") %>%
  filter(Year >= 2015, is.finite(mean)) %>%
  group_by(SSP) %>%
  slice_max(mean, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(text = sprintf("%s (peak year %d)", text_val, Year))

# share of N_min in the cumulative release of N_inorg by 2099 (per model, then mean [min, max])
cum_share <- numbers_per_model %>%
  filter(quantity %in% c("N_inorg_cum_2099_vs_today", "N_min_cum_2099_vs_today")) %>%
  pivot_wider(names_from = quantity, values_from = value) %>%
  mutate(share_pct = 100 * N_min_cum_2099_vs_today / N_inorg_cum_2099_vs_today) %>%
  group_by(SSP) %>%
  summarise(N_min_share_pct = fmt_range(share_pct, digits = 0, unit = "%"), .groups = "drop")

cum_mean <- numbers %>% filter(quantity == "N_inorg_cum_2099_vs_today")
ratio_high_low <- if (all(c("SSP5-8.5", "SSP1-2.6") %in% cum_mean$SSP)) {
  cum_mean$mean[cum_mean$SSP == "SSP5-8.5"] / cum_mean$mean[cum_mean$SSP == "SSP1-2.6"]
} else NA

write_csv(numbers,           file.path(out_dir, "numbers_for_text.csv"))
write_csv(N_thaw_inorg_peak, file.path(out_dir, "numbers_prethaw_peak.csv"))

cat("\n=== Numbers for the text (multi-model mean [min, max] across models) ===\n")
print(numbers %>% select(quantity, SSP, text) %>% pivot_wider(names_from = SSP, values_from = text),
      width = Inf, n = Inf)
cat("\n=== Peak of N_thaw,inorg release (Tg N yr-1 above 1995-2014, 20-yr mean) ===\n")
print(N_thaw_inorg_peak %>% select(SSP, text), width = Inf)
cat("\n=== Share of N_min in the cumulative release of N_inorg by 2099 (%) ===\n")
print(cum_share)
cat("\nRatio SSP5-8.5 / SSP1-2.6 (cumulative release by 2099):", round(ratio_high_low, 2), "\n")


# ------------------------------------------------------------
# 9. Bookkeeping check per model (residuals ~0, f_inorg = 0.01)
# ------------------------------------------------------------
chk <- annual %>%
  filter(kind != "cumulative") %>%
  select(SSP, Model, Year, var, value) %>%
  pivot_wider(names_from = var, values_from = value) %>%
  arrange(SSP, Model, Year) %>%
  group_by(SSP, Model) %>%
  mutate(resid_sum   = N_inorg_pg_monthly - (N_min_pg_monthly + N_thaw_inorg_pg_monthly),
         f_inorg_chk = N_thaw_inorg_pg_monthly / N_thaw_pg,
         pool_resid  = (N_thaw_org_pg - lag(N_thaw_org_pg)) -
           ((1 - f_inorg) * N_thaw_pg - N_min_pg_monthly),
         k_eff       = N_min_pg_monthly / N_thaw_org_pg) %>%
  ungroup()

cat("\n=== Bookkeeping check (max |residual| per model) ===\n")
chk %>%
  group_by(SSP, Model) %>%
  summarise(max_resid_sum  = max(abs(resid_sum), na.rm = TRUE),
            max_pool_resid = max(abs(pool_resid), na.rm = TRUE),
            f_inorg_median = median(f_inorg_chk, na.rm = TRUE),
            k_eff_2080_99  = mean(k_eff[Year >= 2080], na.rm = TRUE),
            .groups = "drop") %>%
  print(n = Inf, width = Inf)


# ------------------------------------------------------------
# 10. Mineralisation rates: xi_env (pool-weighted), k_base * xi_env and the
#     effective rate N_min / N_thaw,org (% per year)
#     present day: one value for all SSPs (each model averaged over its SSPs first);
#     2080-2099: per SSP
# ------------------------------------------------------------
fmt3 <- function(x) fmt_range(x, digits = 3)

rates <- annual %>%
  filter(var %in% c("xi_env_pool_weighted_mean", "N_min_pg_monthly", "N_thaw_org_pg")) %>%
  select(SSP, Model, Year, var, value) %>%
  pivot_wider(names_from = var, values_from = value) %>%
  arrange(SSP, Model, Year) %>%
  group_by(SSP, Model) %>%
  mutate(pool_mean = (lag(N_thaw_org_pg) + N_thaw_org_pg) / 2,      # mean pool in the year
         k_eff_pct = 100 * N_min_pg_monthly / pool_mean) %>%         # % of the pool per year
  ungroup()

rates_per_model <- function(p) rates %>%
  filter(in_p(Year, p)) %>%
  group_by(SSP, Model) %>%
  summarise(xi = mean(xi_env_pool_weighted_mean, na.rm = TRUE),
            k_eff = mean(k_eff_pct, na.rm = TRUE), .groups = "drop")

rate_text <- function(d) d %>%
  summarise(xi_env_pool_weighted = fmt3(xi),
            rate_from_xi_env_pct = fmt3(100 * k_base * xi),    # k_base x xi_env, % per year
            effective_rate_pct   = fmt3(k_eff), .groups = "drop")

cat("\n=== Mineralisation rates, 1995-2014 (all SSPs) ===\n")
rates_per_model(pd) %>% group_by(Model) %>% summarise(xi = mean(xi), k_eff = mean(k_eff)) %>%
  rate_text() %>% print(width = Inf)
cat("\n=== Mineralisation rates, 2080-2099 ===\n")
rates_per_model(fu) %>% group_by(SSP) %>% rate_text() %>% print(width = Inf)

cat("\nDone. Figures in", fig_main_dir, "and", fig_supp_dir, "| tables in", out_dir, "\n")