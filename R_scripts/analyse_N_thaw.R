# ============================================================
# analysis_N_thaw.R
#
# Analysis of the thaw-script output: N in the active layer, N_AL, and the
# thawed N, N_thaw,cum = N_AL - mean N_AL over 1850-1900, per CMIP6 model
#
# Reads, for every SSP and model (written by N_thaw_models.R):
#   output_data_filled/arctic_total_thawed_<ssp>_60N_<model>.nc   N_AL (kg N m-2), one layer per year
#   SSP1-2.6, SSP2-4.5: Nor, MRI, MIROC6, FGOALS
#   SSP3-7.0, SSP5-8.5: Nor, MRI, MIROC6, FGOALS, E3SM
#
# Uncertainty everywhere: every quantity is computed per model first,
# then multi-model mean [min, max] across models (SD kept in the csv files).
# Plotting style: R_scripts/plot_style.R
#
# Steps
#   1. Land cover on the thawed-N grid (biome split)
#   2. Pan-Arctic and biome thawed N stock per year and model (Pg N)
#   3. Numbers for the text (multi-model mean [min, max])
#   4. N stock 0-3 m and 0-5 m in the domain
#   5. Time series of N_thaw,cum per model and SSP (Pg N)
#   5c. Time series per SSP (4 panels), models by colour
#   5d. Multi-model mean + min-max range across models
#   6. Maps of the change in N_thaw,cum, 2080-2099 relative to 1995-2014 (kg N m-2, multi-model mean)
#   6b. Main-text map figure: present-day N_AL | anomaly SSP1-2.6, SSP3-7.0, SSP5-8.5
#   6c. Single supplementary maps: present-day N_AL, N_thaw,cum (1995-2014 vs 1850-1900),
#       SSP2-4.5 anomaly
#   7. Land-cover classes (biome map) and N depth profiles
#   All multi-panel figures are numbered (a), (b), (c), ...
#
# Labels: N_thaw,cum for all changes (relative to 1850-1900, and also relative to
#         1995-2014: the 1850-1900 baseline cancels, so a change in N_thaw,cum equals
#         the change in N_AL); N_AL only for the absolute present-day stock.
#         No Delta, as in the other figures; the reference period goes in the caption.
#
# Tables in analysis/analysis_N_thaw/; figures in graphs/main_text (Figure 3),
# graphs/supplementary (Figure S1, S5, S6) and graphs/additional_graphs/analysis_N_thaw/
#
# Run after N_thaw_models.R (all SSPs and models).
# ============================================================

library(terra)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(zoo)
library(sf)
library(rnaturalearth)
library(patchwork)   # four-panel main-text map figure
source("R_scripts/config.R")
source("R_scripts/plot_style.R")       # ssp_colors, theme_paper(), plot_timeseries(), save_paper()


# ------------------------------------------------------------
# 0. Settings
# ------------------------------------------------------------
data_dir <- thaw_data_dir
out_dir  <- analysis_folder("analysis_N_thaw")      # tables: analysis/analysis_N_thaw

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

thawed_fmt <- "arctic_total_thawed_%s_60N_%s.nc"     # %s = SSP, %s = model

# inputs of the thaw script (biome split and 3 m / 5 m stocks)
N_file  <- "input_data/TN_30deg_corr.nc"
LC_file <- "input_data/LC_60deg.nc"
common_extent <- ext(-179.95, 179.95, 60, 90)

taiga_classes    <- c(1, 2, 3, 4, 5, 8, 9)
tundra_classes   <- c(6, 7, 10, 12, 14)
wetlands_classes <- 11
barren_classes   <- c(13, 15, 16)

params <- list(taiga  = c(a = 0.007, b = 0.097,  k = 2.7),
               tundra = c(a = 0.010, b = 0.017,  k = 1.9),
               barren = c(a = 0.000, b = 0.0161, k = 1.6))
f_inorg   <- 0.01
max_depth <- 5

first_year     <- 1850
preind_period  <- c(1850, 1900)
present_period <- c(1995, 2014)   # present day: last 20 years of the historical run
future_period  <- c(2080, 2099)

# figures: main text -> fig_main_dir, supplement -> fig_supp_dir, all others -> fig_dir (config.R)
fig_dir <- extra_fig_folder("analysis_N_thaw")

# ---- Figure 3 (time series + four maps, one file), same layout as Figure 2 (ALD_models_plot.R) ----
# full text width of the AGU template (16.5 cm); with a ~7-line caption about half a page.
# Include in LaTeX with \includegraphics[width=\textwidth]{Fig3_Nthaw} (no rescaling, so the
# font sizes below are the printed sizes)
fig3_widths  <- c(0.87, 1.13)            # time series (a) : map block (b)-(e)
# reference of the time series in panel (a): "present" = relative to 1995-2014 (as Figure 2a and
# the change maps (c)-(e)); "preind" = N_thaw,cum relative to 1850-1900
fig3_ts_reference <- "present"
fig3_size_cm <- c(width = 16.5, height = 7.5)
# text sizes of Figure 3 (pt at the printed size), as in Figure 2; nothing below 5 pt
fig3_pt <- c(axis_title = 7, axis_text = 6, legend = 5, map_title = 5, cbar_title = 5,
             cbar_text = 5, tag = 6)
# present-day map (b): colour scale capped at this quantile of the map (deeper cells: darkest colour)
pd_cap_q <- 0.98
# latitude/longitude labels on the present-day map (b) and the biome map (Figure 1)
latlon_bold   <- TRUE
latlon_colour <- "grey20"
latlon_box    <- TRUE      # labels on a semi-transparent white box, readable on any map colour
dir.create(file.path(fig_dir, "single"), recursive = TRUE, showWarnings = FALSE)

hist_end <- 2014          # last historical year (grey in the time series)
roll_k   <- 20            # running-mean window [yr]

# time series of total (organic + inorganic) N, in Pg N
#   "preind"  = relative to 1850-1900: N_thaw,cum, as in the Methods
#   "present" = relative to 1995-2014 (change in N_thaw,cum = change in N_AL)
ts_references <- c("preind", "present")   # all time-series figures are made for both references

in_p <- function(y, p) y >= p[1] & y <= p[2]

layer_years <- function(r) {
  tt <- time(r)
  yrs <- if (inherits(tt, "Date") || inherits(tt, "POSIXt")) as.integer(format(tt, "%Y")) else as.integer(tt)
  if (length(yrs) != nlyr(r) || any(is.na(yrs))) yrs <- first_year + seq_len(nlyr(r)) - 1
  yrs
}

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

thawed_path <- function(s, m) file.path(data_dir, sprintf(thawed_fmt, s, m))

# ---- Panel numbering: (a), (b), (c), ... for all multi-panel figures ----
roman <- function(n) letters[n]          # panel letters a, b, c, ... (AGU: no Roman numerals)
roman_panels <- function(x) {                  # prefix facet titles with (a), (b), ... in level order
  x  <- droplevels(factor(x))
  lv <- levels(x)
  factor(paste0("(", roman(as.integer(x)), ") ", as.character(x)),
         levels = paste0("(", roman(seq_along(lv)), ") ", lv))
}

# model colours: Tol high contrast + light blue + black, distinguishable in all colour-vision types
model_cols <- c("NorESM2-LM" = "#004488", "MRI-ESM2-0" = "#DDAA33", "MIROC6" = "#BB5566",
                "FGOALS-f3-L"  = "#66CCEE", "E3SM-1-0"   = "#000000")


# ------------------------------------------------------------
# 1. Land cover on the thawed-N grid (for the biome split)
# ------------------------------------------------------------
template <- rast(thawed_path(ssps[1], models_per_ssp[[ssps[1]]][1]))[[1]]

LC <- resample(crop(rast(LC_file), common_extent), template, method = "near")
biome <- ifel(LC %in% taiga_classes, 1,
              ifel(LC %in% tundra_classes, 2,
                   ifel(LC %in% wetlands_classes, 3,
                        ifel(LC %in% barren_classes, 4, NA))))
biome_names <- c("1" = "Taiga", "2" = "Tundra", "3" = "Wetlands", "4" = "Barren")

area_m2 <- cellSize(template, unit = "m")


# ------------------------------------------------------------
# 2. Pan-Arctic and biome totals per year and model (Pg N)
# ------------------------------------------------------------
rows <- list()

for (s in ssps) for (m in models_per_ssp[[s]]) {
  f <- thawed_path(s, m)
  if (!file.exists(f)) { warning("Missing: ", f); next }
  cat("Reading", f, "\n")
  
  r    <- rast(f)
  if (!compareGeom(r, template, stopOnError = FALSE)) stop("Grid differs from template: ", f)
  yrs  <- layer_years(r)
  r_kg <- r * area_m2                                   # kg N per cell
  
  rows[[length(rows) + 1]] <- tibble(
    SSP = ssp_labels[[s]], Model = model_labels[[m]], Region = "Pan-Arctic", Year = yrs,
    stock_Pg = global(r_kg, "sum", na.rm = TRUE)[, 1] / 1e12
  )
  
  z <- zonal(r_kg, biome, fun = "sum", na.rm = TRUE)
  z_long <- z %>%
    pivot_longer(-1, names_to = "layer", values_to = "kg") %>%
    mutate(Region = biome_names[as.character(.[[1]])],
           Year   = rep(yrs, times = nrow(z)),
           stock_Pg = kg / 1e12)
  rows[[length(rows) + 1]] <- tibble(SSP = ssp_labels[[s]], Model = model_labels[[m]],
                                     Region = z_long$Region, Year = z_long$Year,
                                     stock_Pg = z_long$stock_Pg)
}

stocks <- bind_rows(rows) %>%
  group_by(SSP, Model, Region) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(rel_preind = stock_Pg - mean(stock_Pg[in_p(Year, preind_period)]),   # as in the mineralisation model
         anom_pd    = stock_Pg - mean(stock_Pg[in_p(Year, present_period)])) %>%
  ungroup()

cat("\nModels per SSP:\n")
print(stocks %>% distinct(SSP, Model) %>% count(SSP, name = "n_models"))

write_csv(stocks, file.path(out_dir, "thawed_N_stocks_by_model.csv"))


# ------------------------------------------------------------
# 3. Numbers for the text: per model, then mean [min, max] across models
# ------------------------------------------------------------
per_model <- stocks %>%
  group_by(SSP, Model, Region) %>%
  summarise(pi = mean(stock_Pg[in_p(Year, preind_period)]),
            pd = mean(stock_Pg[in_p(Year, present_period)]),
            fu = mean(stock_Pg[in_p(Year, future_period)]),
            .groups = "drop") %>%
  mutate(hist = pd - pi,                      # 1850-1900 -> 1995-2014
         fut  = fu - pd,                      # 1995-2014 -> 2080-2099
         fut_pct_of_present = 100 * fut / pd) %>%
  group_by(SSP, Model) %>%                    # biome share of the future change, per model
  mutate(fut_share_pct = ifelse(Region == "Pan-Arctic", NA,
                                100 * fut / sum(fut[Region != "Pan-Arctic"]))) %>%
  ungroup()

write_csv(per_model, file.path(out_dir, "thawed_N_numbers_per_model.csv"))

numbers <- per_model %>%
  group_by(SSP, Region) %>%
  summarise(
    n_models                     = n(),
    present_stock                = mean(pd),                 present_stock_sd   = sd_models(pd),
    hist_change                  = mean(hist),               hist_change_sd     = sd_models(hist),
    fut_change                   = mean(fut),                fut_change_sd      = sd_models(fut),
    fut_change_pct_of_present    = mean(fut_pct_of_present), fut_change_pct_sd  = sd_models(fut_pct_of_present),
    fut_share_pct_sd             = sd_models(fut_share_pct),     # before fut_share_pct is overwritten
    fut_share_pct_text           = fmt_range(fut_share_pct, digits = 0, unit = "%"),
    fut_share_pct                = mean(fut_share_pct),
    present_stock_text           = fmt_range(pd,   unit = "Pg N"),
    hist_change_text             = fmt_range(hist, unit = "Pg N"),
    fut_change_text              = fmt_range(fut,  unit = "Pg N"),
    fut_change_pct_text          = fmt_range(fut_pct_of_present, digits = 0, unit = "%"),
    .groups = "drop"
  ) %>%
  mutate(SSP = factor(SSP, levels = unname(ssp_labels))) %>%
  arrange(Region, SSP)

write_csv(numbers, file.path(out_dir, "thawed_N_numbers_for_text.csv"))

# present day and historical change: one value for all SSPs
# (each model averaged over its SSP runs, then mean [min, max] across models)
numbers_present <- per_model %>%
  group_by(Model, Region) %>%
  summarise(pd = mean(pd), hist = mean(hist), .groups = "drop") %>%
  group_by(Region) %>%
  summarise(n_models           = n(),
            present_stock_text = fmt_range(pd,   unit = "Pg N"),
            hist_change_text   = fmt_range(hist, unit = "Pg N"),
            .groups = "drop")
write_csv(numbers_present, file.path(out_dir, "thawed_N_numbers_present_day.csv"))
cat("\n=== Thawed N, present day (1995-2014) and change since 1850-1900, all SSPs, mean [min, max] ===\n")
print(numbers_present, width = Inf)

cat("\n=== Pan-Arctic thawed N, change 1995-2014 -> 2080-2099, multi-model mean [min, max] ===\n")
print(numbers %>% filter(Region == "Pan-Arctic") %>%
        select(SSP, n_models, fut_change_text, fut_change_pct_text),
      width = Inf)

cat("\n=== By biome: future change 1995-2014 -> 2080-2099 (Pg N) and share (%) ===\n")
print(numbers %>% filter(Region != "Pan-Arctic") %>%
        select(SSP, Region, n_models, fut_change_text, fut_share_pct_text), n = Inf, width = Inf)


# ------------------------------------------------------------
# 4. N stock 0-3 m and 0-5 m in the domain
#    (same profile formulas as N_thaw_models.R, z* = 5 m everywhere)
# ------------------------------------------------------------
N_org <- crop(rast(N_file, lyr = 1), common_extent)
land_cover_N   <- resample(crop(rast(LC_file), common_extent), N_org, method = "near")

profile_integral <- function(z, a, b, k) a * z + (b / k) * (1 - exp(-k * z))

stock_5m <- function(classes, p) {
  (N_org * (land_cover_N %in% classes)) / profile_integral(3, p["a"], p["b"], p["k"]) *
    profile_integral(max_depth, p["a"], p["b"], p["k"]) / (1 - f_inorg)
}

N5 <- stock_5m(taiga_classes,  params$taiga) +
  stock_5m(tundra_classes, params$tundra) +
  stock_5m(barren_classes, params$barren) +
  (N_org * (land_cover_N == wetlands_classes)) / 3 * max_depth / (1 - f_inorg)
N3 <- N_org / (1 - f_inorg)
area_N <- cellSize(N_org, unit = "m")

cat("\nN stock 0-3 m in the domain:", round(global(N3 * area_N, "sum", na.rm = TRUE)[1, 1] / 1e12, 1), "Pg N\n")
cat("N stock 0-5 m in the domain:", round(global(N5 * area_N, "sum", na.rm = TRUE)[1, 1] / 1e12, 1), "Pg N\n")


# ------------------------------------------------------------
# 5. Time series: thawed N per model and SSP (Pg N)
#    thin = annual, thick = 20-yr running mean, line type = model,
#    colour = SSP (historical in grey), shading = range across models
# ------------------------------------------------------------
for (ts_reference in ts_references) {   # 1850-1900 and present day (1995-2014)
  cat("\nTime series relative to", ts_reference, "\n")
  ts_col <- if (ts_reference == "preind") "rel_preind" else "anom_pd"
  ts_lab <- expression(N[thaw*","*cum] ~ "(Pg N)")    # both references (caption: reference period)
  
  df_ts <- stocks %>%
    filter(Region == "Pan-Arctic") %>%
    mutate(y = .data[[ts_col]]) %>%                               # total N (organic + inorganic), Pg N
    group_by(SSP, Model) %>%
    arrange(Year, .by_group = TRUE) %>%
    mutate(y20 = rollmean(y, roll_k, fill = NA, align = "center")) %>%
    ungroup() %>%
    mutate(SSP          = factor(SSP, levels = names(ssp_colors)),
           colour_group = ifelse(Year <= hist_end, "Historical", as.character(SSP)),
           line_id      = paste(SSP, Model))
  
  # envelope (min-max across models) of the 20-yr running mean
  df_env <- df_ts %>%
    filter(is.finite(y20)) %>%
    group_by(colour_group, Year) %>%
    summarise(ymin = min(y20), ymax = max(y20), .groups = "drop")
  df_env <- bind_rows(df_env,                                       # connect bands at 2014/2015
                      df_env %>% filter(Year == hist_end) %>% select(-colour_group) %>%
                        tidyr::crossing(colour_group = levels(df_ts$SSP)))
  
  ts_colours <- c(ssp_colors, "Historical" = "grey40")
  
  p_ts <- ggplot(df_ts, aes(x = Year, group = interaction(line_id, colour_group))) +
    geom_ribbon(data = df_env, inherit.aes = FALSE,
                aes(x = Year, ymin = ymin, ymax = ymax, fill = colour_group, group = colour_group),
                alpha = 0.15) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = hist_end + 0.5, linetype = "dashed", linewidth = 0.3) +
    geom_line(aes(y = y, colour = colour_group), linewidth = 0.15, alpha = 0.35) +
    geom_line(aes(y = y20, colour = colour_group, linetype = Model), linewidth = 0.5, na.rm = TRUE) +
    scale_colour_manual(values = ts_colours, breaks = names(ssp_colors), name = NULL) +
    scale_fill_manual(values = ts_colours, guide = "none") +
    scale_linetype_manual(values = c("solid", "dashed", "dotted", "dotdash", "longdash"), name = NULL) +
    scale_x_continuous(limits = c(1850, 2100), breaks = seq(1900, 2100, 50)) +
    labs(x = "Year", y = ts_lab) +
    theme_paper() +
    theme(legend.position = "bottom", legend.box = "vertical",
          plot.background = element_rect(fill = "white", colour = NA))
  
  print(p_ts)
  save_paper(p_ts, file.path(fig_dir, paste0("Fig_thawed_N_models_", ts_reference)),
             width = 8.5, height = 6)
  
  write_csv(df_ts %>% select(SSP, Model, Year, y, y20),
            file.path(out_dir, paste0("thawed_N_timeseries_Pg_", ts_reference, ".csv")))
  
  # ---- 5b. same quantity as multi-model mean +/- SD (reference only; results are reported as
  #          mean [min, max], see 5d: Fig_thawed_N_mean_minmax) ----
  #    thin line = annual multi-model mean; thick line = mean of the 20-yr running means;
  #    ribbon = SD across models of the 20-yr running means
  df_mm <- df_ts %>%
    group_by(SSP, Year) %>%
    summarise(y_mean   = mean(y),
              y20_mean = mean(y20),
              sd20     = sd_models(y20),
              min20    = min_models(y20),
              max20    = max_models(y20),
              .groups  = "drop")
  
  p_mm <- plot_timeseries(df_mm, y = "y_mean", y20 = "y20_mean", sd = "sd20",
                          ylab = ts_lab, zero = TRUE)
  print(p_mm)
  save_paper(p_mm, file.path(fig_dir, paste0("Fig_thawed_N_mean_sd_", ts_reference)),
             width = 8.5, height = 6)
  write_csv(df_mm, file.path(out_dir, paste0("thawed_N_timeseries_mean_sd_Pg_", ts_reference, ".csv")))
  
  # ---- 5c. one panel per SSP, models by colour (supplement) ----
  #    with running mean: thin = annual, thick = 20-yr running mean, band = min-max of the running means
  #    without (present-day reference): annual values only, band = min-max of the annual values
  facet_rm <- ts_reference != "present"        # no 20-yr running mean relative to present day
  df_ts_facet <- df_ts %>% mutate(SSP_panel = roman_panels(SSP))
  panel_lookup <- setNames(levels(df_ts_facet$SSP_panel), levels(droplevels(df_ts$SSP)))
  
  df_env_ssp <- df_ts %>%
    mutate(y_env = if (facet_rm) y20 else y) %>%
    filter(is.finite(y_env)) %>%
    group_by(SSP, Year) %>%
    summarise(ymin = min(y_env), ymax = max(y_env), .groups = "drop") %>%
    mutate(SSP_panel = factor(panel_lookup[as.character(SSP)], levels = levels(df_ts_facet$SSP_panel)))
  
  p_ts_facet <- ggplot(df_ts_facet, aes(x = Year)) +
    geom_ribbon(data = df_env_ssp, inherit.aes = FALSE,
                aes(x = Year, ymin = ymin, ymax = ymax, fill = SSP), alpha = 0.15) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = hist_end + 0.5, linetype = "dashed", linewidth = 0.3) +
    (if (facet_rm) {
      list(geom_line(aes(y = y, colour = Model), linewidth = 0.15, alpha = 0.7),
           geom_line(aes(y = y20, colour = Model), linewidth = 0.3, na.rm = TRUE))
    } else {
      geom_line(aes(y = y, colour = Model), linewidth = 0.3)
    }) +
    scale_colour_manual(values = model_cols, breaks = names(model_cols), name = NULL) +
    scale_fill_manual(values = ssp_colors, guide = "none") +
    scale_x_continuous(limits = c(1850, 2100), breaks = seq(1900, 2100, 50)) +
    facet_wrap(~ SSP_panel, ncol = 2) +
    labs(x = "Year", y = ts_lab) +
    theme_paper() +
    theme(legend.position = "bottom",
          strip.text      = element_text(size = 6, face = "bold"),
          panel.spacing   = unit(0.4, "cm"),
          plot.background = element_rect(fill = "white", colour = NA)) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.8)))
  
  print(p_ts_facet)
  # the present-day version is the supplementary figure; the 1850-1900 version is additional
  save_paper(p_ts_facet, file.path(if (ts_reference == "present") fig_supp_dir else fig_dir,
                                   paste0("Fig_thawed_N_models_by_SSP_", ts_reference)),
             width = 15, height = 10)
  
  # ---- 5d. multi-model mean + min-max range across models (20-yr running means) ----
  df_range_hist <- df_ts %>%                    # historical: one grey band over all models
    filter(Year <= hist_end, is.finite(y20)) %>%
    group_by(Year) %>%
    summarise(ymin = min(y20), ymax = max(y20), .groups = "drop")
  df_range_fut <- df_ts %>%
    filter(Year > hist_end, is.finite(y20)) %>%
    group_by(SSP, Year) %>%
    summarise(ymin = min(y20), ymax = max(y20), .groups = "drop")
  
  p_mm_range <- plot_timeseries(df_mm, y = "y_mean", y20 = "y20_mean", sd = NULL,
                                ylab = ts_lab, zero = TRUE) +
    geom_ribbon(data = df_range_hist, inherit.aes = FALSE,
                aes(x = Year, ymin = ymin, ymax = ymax), fill = "grey40", alpha = 0.2) +
    geom_ribbon(data = df_range_fut, inherit.aes = FALSE,
                aes(x = Year, ymin = ymin, ymax = ymax, fill = SSP, group = SSP), alpha = 0.2)
  n_l <- length(p_mm_range$layers)              # ribbons to the back, lines on top
  p_mm_range$layers <- p_mm_range$layers[c((n_l - 1):n_l, 1:(n_l - 2))]
  
  print(p_mm_range)
  if (ts_reference == fig3_ts_reference) p_ts_fig3 <- p_mm_range   # panel (a) of Figure 3 (section 6d)
  save_paper(p_mm_range, file.path(fig_dir, paste0("Fig_thawed_N_mean_minmax_", ts_reference)),
             width = 8.5, height = 6)
}   # end of loop over ts_references


# ------------------------------------------------------------
# 6. Maps of the change in N_thaw,cum: 2080-2099 relative to 1995-2014 (kg N m-2)
#    change computed per model, then averaged over the models of each SSP
# ------------------------------------------------------------
polar_crs <- "+proj=stere +lat_0=90 +lat_ts=71 +lon_0=0 +datum=WGS84 +units=m"
coast_polar     <- st_transform(ne_countries(scale = "medium", returnclass = "sf"), crs = polar_crs)

to_polar_df <- function(r, label) {
  d <- as.data.frame(project(r, polar_crs, res = 25000, method = "bilinear"), xy = TRUE, na.rm = TRUE)
  names(d)[3] <- "value"
  d$panel <- label
  d
}

# compact map theme (same as the z* maps); titles go in the caption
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
    geom_sf(data = coast_polar, fill = NA, color = "grey20", linewidth = 0.1) +
    coord_sf(xlim = range(d$x), ylim = range(d$y), crs = polar_crs, expand = FALSE) +
    fill_scale +
    facet_wrap(~ panel, ncol = ncol) +
    labs(x = NULL, y = NULL) +
    map_theme()
}

change_one_model <- function(f) {
  r   <- rast(f)
  yrs <- layer_years(r)
  (mean(r[[which(in_p(yrs, future_period))]]) - mean(r[[which(in_p(yrs, present_period))]]))         # kg N m-2
}

ssp_order <- ssps[match(names(ssp_colors), ssp_labels[ssps])]     # SSP1-2.6 ... SSP5-8.5

nmap_df <- bind_rows(lapply(ssp_order, function(s) {
  files <- thawed_path(s, models_per_ssp[[s]])
  files <- files[file.exists(files)]
  to_polar_df(mean(rast(lapply(files, change_one_model)), na.rm = TRUE), ssp_labels[[s]])
})) %>%
  mutate(panel = factor(panel, levels = ssp_labels[ssp_order]))

# TRUE = colours capped at the 99th percentile (a few extreme cells otherwise
#        compress the scale); FALSE = full range of the data
use_cap <- FALSE

map_range <- range(nmap_df$value, na.rm = TRUE)
map_lims  <- if (use_cap) c(0, quantile(nmap_df$value, 0.99, na.rm = TRUE)) else
  c(min(0, map_range[1]), map_range[2])
nthaw_scale <- scale_fill_viridis_c(option = "viridis", direction = -1, limits = map_lims,
                                    oob = scales::squish,
                                    name = expression(N[thaw*","*cum] ~ "(kg N m"^-2*")"))
cat("N_thaw,cum change maps: colour range", paste(signif(map_lims, 3), collapse = " to "), "kg N m-2",
    if (use_cap) "(capped at the 99th percentile)" else "(full range)", "\n")

# all four SSPs, 2 x 2
p_nmap <- map_plot(nmap_df, nthaw_scale, ncol = 2)
print(p_nmap)
save_paper(p_nmap, file.path(fig_dir, "map_Nthaw_change_2x2"), width = 7.5, height = 7.5)

# ---- map columns matching the z* map rows of the ALD script ----
# z* (ALD script): 2 x 2, rows = SSPs (main: SSP1-2.6 / SSP5-8.5;
#                  supplement: SSP2-4.5 / SSP3-7.0), legend right, 7 x 6 cm
# here:            one column with the same SSP rows and the same height (6 cm),
#                  so it can be placed directly to the right of the z* maps
map_col <- function(ssp_codes) {
  panels <- unname(ssp_labels[ssp_codes])
  d <- nmap_df %>% filter(panel %in% panels) %>%
    mutate(panel = factor(as.character(panel), levels = panels))
  map_plot(d, nthaw_scale, ncol = 1) +
    theme(legend.position   = "right",
          legend.key.width  = unit(0.15, "cm"),
          legend.key.height = unit(0.9, "cm"),
          legend.title      = element_text(size = 5, vjust = 0.5),
          legend.box.margin = margin(0, 0, 0, -2),
          strip.text        = element_text(size = 4.5, face = "bold", margin = margin(0, 0, 0.5, 0)))
}

p_nmap_main <- map_col(c("126", "585"))     # same rows as map_zstar_main
p_nmap_supp <- map_col(c("245", "370"))     # same rows as map_zstar_supplement
print(p_nmap_main); print(p_nmap_supp)
save_paper(p_nmap_main, file.path(fig_dir, "map_Nthaw_change_main"),       width = 4, height = 6)
save_paper(p_nmap_supp, file.path(fig_dir, "map_Nthaw_change_supplement"), width = 4, height = 6)

# every SSP as its own map (8.5 x 6 cm), same colour scale
for (pn in levels(nmap_df$panel)) {
  p1 <- map_plot(nmap_df %>% filter(panel == pn), nthaw_scale, ncol = 1)
  save_paper(p1, file.path(fig_dir, "single", paste0("map_Nthaw_change_", gsub("[^A-Za-z0-9]+", "_", pn))),
             width = 8.5, height = 6)
}

# ------------------------------------------------------------
# 6b. Main-text figure (2 x 2), same layout as the z* figure of the ALD script:
#   (b)     present-day N in the active layer, N_AL (1995-2014, kg N m-2): historical run, the same for
#           all SSPs, so each model is first averaged over its SSP runs, then across the models
#   (c)-(e) anomaly 2080-2099 minus 1995-2014 for SSP1-2.6, SSP3-7.0, SSP5-8.5 (as nmap_df)
#   panel labels (b)-(e), because the time series is panel (a) of Figure 3 (section 6d);
#   latitude/longitude labels in the present-day map (AGU: maps must show lat/lon)
#   SSP2-4.5 anomaly: single map (single/map_Nthaw_change_SSP2_4_5, above)
#   one colour scale for all four panels; saved large (15 x 12 cm) and small (7.5 x 7.5 cm)
# ------------------------------------------------------------
main_change_ssps <- c("126", "370", "585")

present_one_model <- function(f) {
  r   <- rast(f)
  yrs <- layer_years(r)
  mean(r[[which(in_p(yrs, present_period))]])                              # kg N m-2
}
all_models <- unique(unlist(models_per_ssp))
pd_model_maps <- lapply(all_models, function(m) {
  files <- thawed_path(names(models_per_ssp)[sapply(models_per_ssp, function(x) m %in% x)], m)
  files <- files[file.exists(files)]
  if (length(files) == 0) return(NULL)
  mean(rast(lapply(files, present_one_model)), na.rm = TRUE)
})
pd_all     <- mean(rast(Filter(Negate(is.null), pd_model_maps)), na.rm = TRUE)
d_pd_all   <- to_polar_df(pd_all, "pd")
d_main_chg <- lapply(main_change_ssps, function(s) nmap_df %>% filter(panel == ssp_labels[[s]]))

main_max   <- max(c(d_pd_all$value, unlist(lapply(d_main_chg, `[[`, "value"))), na.rm = TRUE)
# shared scale for the present-day stock (N_AL) and the changes (N_thaw,cum):
# neutral label "N"; the panels are explained in the caption
main_scale <- scale_fill_viridis_c(option = "viridis", direction = -1,
                                   limits = c(0, main_max), oob = scales::squish,
                                   name = expression("N (kg N m"^-2*")"))
main_versions <- list(
  large = list(size = c(15, 12), strip = 7, tag = 7, leg_title = 7, leg_text = 6,
               legend = "right", key_w = 0.2, key_h = 0.9, latlon_size = 1.8,
               pd_title  = paste0("Present day (", present_period[1], "\u2013", present_period[2], ")"),
               chg_title = function(s) paste(ssp_labels[[s]], "anomaly")),
  small = list(size = c(7.5, 7.5), strip = 5, tag = 5.5, leg_title = 5, leg_text = 4.5,
               legend = "bottom", key_w = 1, key_h = 0.15, latlon_size = 1.2,
               pd_title  = paste0(present_period[1], "\u2013", present_period[2]),
               chg_title = function(s) ssp_labels[[s]]),
  # maps of Figure 3 (section 6d): text sizes from fig3_pt, colour bars on the right
  #   (colour bar length = 5 x key_h cm; two bars stacked next to the maps)
  fig3  = list(size = c(8.25, 7.5), strip = fig3_pt[["map_title"]], tag = fig3_pt[["tag"]],
               leg_title = fig3_pt[["cbar_title"]], leg_text = fig3_pt[["cbar_text"]],
               legend = "right", key_w = 0.2, key_h = 0.45, latlon_size = 1.6,
               pd_title  = paste0(present_period[1], "\u2013", present_period[2]),
               chg_title = function(s) ssp_labels[[s]])
)

# version with separate scales (recommended for the paper): (b) present-day stock N_AL on its
# own scale (cividis), (c)-(e) changes in N_thaw,cum on one shared scale (viridis); two legends
chg_max   <- max(unlist(lapply(d_main_chg, `[[`, "value")), na.rm = TRUE)
#   present-day scale capped at the pd_cap_q quantile (rounded up to 0.1 kg N m-2), so a few
#   N-rich cells do not compress the colours of the rest of the map
pd_nmax   <- ceiling(quantile(d_pd_all$value, pd_cap_q, na.rm = TRUE) * 10) / 10
cat(sprintf("Present-day map (b): colour scale 0-%.1f kg N m-2 (%.0fth percentile); %.1f %% of the cells are higher\n",
            pd_nmax, 100 * pd_cap_q, 100 * mean(d_pd_all$value > pd_nmax, na.rm = TRUE)))
pd_scale  <- scale_fill_viridis_c(option = "cividis", direction = -1,
                                  limits = c(0, pd_nmax), oob = scales::squish,
                                  name = expression(N[AL] ~ "(kg N m"^-2*")"))
chg_scale <- scale_fill_viridis_c(option = "viridis", direction = -1,
                                  limits = c(0, chg_max), oob = scales::squish,
                                  name = expression(N[thaw*","*cum] ~ "(kg N m"^-2*")"))

# 2 x 2 grid of the four maps; the present-day map also gets latitude/longitude labels
map_grid <- function(v, pd_fill = main_scale, chg_fill = main_scale) {
  one_map <- function(d, title, fill_scale) {
    # single panel each; panel labels come from the patchwork tags (b), (c), ...
    map_plot(d %>% mutate(panel = title), fill_scale, ncol = 1, number = FALSE) +
      theme(legend.position   = v$legend,
            legend.key.width  = unit(v$key_w, "cm"),
            legend.key.height = unit(v$key_h, "cm"),
            legend.title      = element_text(size = v$leg_title, vjust = if (v$legend == "bottom") 1 else 0.5),
            legend.text       = element_text(size = v$leg_text),
            strip.text        = element_text(size = v$strip, face = "bold", margin = margin(0, 0, 0.5, 0))) +
      (if (v$legend == "bottom") guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5)) else NULL)
  }
  p_pd  <- one_map(d_pd_all, v$pd_title, pd_fill) +
    latlon_labels(polar_crs, size = v$latlon_size, bold = latlon_bold, colour = latlon_colour,
                  box = latlon_box)
  p_chg <- Map(function(d, s) one_map(d, v$chg_title(s), chg_fill), d_main_chg, main_change_ssps)
  
  (p_pd | p_chg[[1]]) / (p_chg[[2]] | p_chg[[3]]) +
    plot_layout(guides = "collect") &
    theme(legend.position  = v$legend,
          legend.box       = "vertical",                    # two legends: stacked, not side by side
          legend.spacing.y = unit(0.5, "mm"))
}

# maps only, labelled (b)-(e) (panel (a) = time series, if the figure is assembled elsewhere)
make_main_maps <- function(v, pd_fill = main_scale, chg_fill = main_scale) {
  map_grid(v, pd_fill, chg_fill) +
    plot_annotation(tag_levels = panel_tags(4, from = 2)) &
    theme(plot.tag = element_text(size = v$tag, face = "bold"))
}

for (nm in c("large", "small")) {
  v <- main_versions[[nm]]
  p_main_maps <- make_main_maps(v)
  print(p_main_maps)
  save_paper(p_main_maps, file.path(fig_dir, paste0("map_Nthaw_main_pd_change_", nm)),
             width = v$size[1], height = v$size[2])
  
  # additional version: present day on its own colour scale
  p_main_sep <- make_main_maps(v, pd_fill = pd_scale, chg_fill = chg_scale)
  print(p_main_sep)
  save_paper(p_main_sep, file.path(fig_dir, paste0("map_Nthaw_main_pd_change_sepscale_", nm)),
             width = v$size[1], height = v$size[2])
}

# ---- 6d. Figure 3 as one file (AGU revision: one file per figure) ----
#   (a) N_thaw,cum relative to 1850-1900 (multi-model mean + min-max range, section 5d)
#   (b)-(e) maps (fig3 version); fig3_sepscale = TRUE: N_AL and N_thaw,cum on separate scales
#   size, widths and text sizes: fig3_size_cm, fig3_widths, fig3_pt (section 0)
fig3_sepscale <- TRUE
v3 <- main_versions$fig3
fig3_ts <- p_ts_fig3 +
  guides(colour = guide_legend(nrow = 2)) +                   # SSP legend on two rows (narrow panel)
  theme(axis.text   = element_text(size = fig3_pt[["axis_text"]]),
        axis.title  = element_text(size = fig3_pt[["axis_title"]]),
        legend.text = element_text(size = fig3_pt[["legend"]]),
        legend.key.size = unit(0.3, "cm"),
        legend.margin = margin(0, 0, 0, 0))
# the map block is wrapped, so its colour bars stay next to the maps and its tags run (b)-(e)
fig3_maps <- wrap_elements(full = if (fig3_sepscale) make_main_maps(v3, pd_fill = pd_scale, chg_fill = chg_scale) else
  make_main_maps(v3))
fig3 <- (fig3_ts | fig3_maps) +
  plot_layout(widths = fig3_widths) +
  plot_annotation(tag_levels = list(c("(a)", ""))) &         # (b)-(e) come from make_main_maps()
  theme(plot.tag = element_text(size = fig3_pt[["tag"]], face = "bold"))
print(fig3)
save_paper(fig3, file.path(fig_main_dir, "Fig3_Nthaw"),
           width = fig3_size_cm[["width"]], height = fig3_size_cm[["height"]], png = TRUE)

# ---- 6c. single maps for the supplement (8.5 x 6 cm), same style as the single z* maps ----
#   present day (1995-2014), each model averaged over its SSP runs, then across models:
#     (1) absolute: N in the active layer, N_AL (as panel (b) of the main figure)
#     (2) N_thaw,cum: relative to pre-industrial (1995-2014 minus 1850-1900)
#   (3) SSP2-4.5 anomaly 2080-2099 minus 1995-2014 (the SSP missing from the main figure)
#   (1) on the N_AL scale of the main figure (pd_scale), (2) and (3) on the N_thaw,cum change
#   scale (chg_scale), so they can be compared with the panels of the main figure
#   (map (2) is also saved on its own scale)
preind_anom_one_model <- function(f) {
  r   <- rast(f)
  yrs <- layer_years(r)
  mean(r[[which(in_p(yrs, present_period))]]) - mean(r[[which(in_p(yrs, preind_period))]])   # kg N m-2
}
pi_model_maps <- lapply(all_models, function(m) {
  files <- thawed_path(names(models_per_ssp)[sapply(models_per_ssp, function(x) m %in% x)], m)
  files <- files[file.exists(files)]
  if (length(files) == 0) return(NULL)
  mean(rast(lapply(files, preind_anom_one_model)), na.rm = TRUE)
})
pi_anom_all <- mean(rast(Filter(Negate(is.null), pi_model_maps)), na.rm = TRUE)
d_pi_anom   <- to_polar_df(pi_anom_all, "pi")

pd_label  <- paste0(present_period[1], "\u2013", present_period[2])
single_maps <- list(
  Nthaw_present_day          = list(d = d_pd_all,  title = pd_label, scale = pd_scale),     # N_AL
  Nthaw_present_day_vs_preind = list(d = d_pi_anom, title = paste0(pd_label, " vs ",
                                                                   preind_period[1], "\u2013", preind_period[2]),
                                     scale = chg_scale),                                    # N_thaw,cum
  Nthaw_change_SSP2_4_5      = list(d = nmap_df %>% filter(panel == ssp_labels[["245"]]), title = ssp_labels[["245"]],
                                    scale = chg_scale)                                     # N_thaw,cum
)
for (nm in names(single_maps)) {
  sm <- single_maps[[nm]]
  p1 <- map_plot(sm$d %>% mutate(panel = sm$title), sm$scale, ncol = 1, number = FALSE)
  save_paper(p1, file.path(fig_dir, "single", nm), width = 8.5, height = 6)
  print(p1)
}
# pre-industrial anomaly also on its own colour scale (values are smaller than the stock)
p_pi_own <- map_plot(d_pi_anom %>% mutate(panel = single_maps$Nthaw_present_day_vs_preind$title),
                     scale_fill_viridis_c(option = "viridis", direction = -1,
                                          limits = c(0, max(d_pi_anom$value, na.rm = TRUE)), oob = scales::squish,
                                          name = expression(N[thaw*","*cum] ~ "(kg N m"^-2*")")),
                     ncol = 1, number = FALSE)
save_paper(p_pi_own, file.path(fig_dir, "single", "Nthaw_present_day_vs_preind_ownscale"), width = 8.5, height = 6)

# ---- 6e. supplementary figure as one file: (a) present-day N_AL | (b) change under SSP2-4.5 ----
#   same colour scales as Figure 3: (a) as panel (b) (cividis, capped at pd_nmax),
#   (b) as panels (c)-(e) (viridis); lat/lon labels in (a). Same layout as FigS_zstar_pd_SSP245.
supp_map <- function(d, title, fill_scale) {
  map_plot(d %>% mutate(panel = title), fill_scale, ncol = 1, number = FALSE) +
    theme(legend.position   = "right",
          legend.key.width  = unit(0.2, "cm"),
          legend.key.height = unit(0.7, "cm"),                  # colour bar 3.5 cm
          legend.title      = element_text(size = 6),
          legend.text       = element_text(size = 5.5),
          strip.text        = element_text(size = 6.5, face = "bold", margin = margin(0, 0, 0.5, 0)))
}
p_s_pd  <- supp_map(d_pd_all, pd_label, pd_scale) +
  latlon_labels(polar_crs, size = 1.8, bold = latlon_bold, colour = latlon_colour, box = latlon_box)
p_s_245 <- supp_map(nmap_df %>% filter(panel == ssp_labels[["245"]]), ssp_labels[["245"]], chg_scale)
figS_pd_245 <- (p_s_pd | p_s_245) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 7, face = "bold"))
print(figS_pd_245)
save_paper(figS_pd_245, file.path(fig_supp_dir, "FigS_Nthaw_pd_SSP245"), width = 16.5, height = 6.5, png = TRUE)

w_pd <- cellSize(pd_all, mask = TRUE, unit = "m")
cat("\nPresent-day N_AL (", present_period[1], "-", present_period[2], "), all models, pan-Arctic mean: ",
    sprintf("%.2f kg N m-2", global(pd_all * w_pd, "sum", na.rm = TRUE)[1, 1] / global(w_pd, "sum", na.rm = TRUE)[1, 1]),
    "\n", sep = "")

# numbers for the maps: area-weighted pan-Arctic mean change (kg N m-2), mean [min, max] across models
map_numbers <- bind_rows(lapply(ssp_order, function(s) {
  files <- thawed_path(s, models_per_ssp[[s]])
  files <- files[file.exists(files)]
  vals <- sapply(files, function(f) {
    d <- change_one_model(f)
    w <- cellSize(d, mask = TRUE, unit = "m")
    global(d * w, "sum", na.rm = TRUE)[1, 1] / global(w, "sum", na.rm = TRUE)[1, 1]
  })
  tibble(SSP = ssp_labels[[s]], n_models = length(vals),
         mean_kgm2 = mean(vals), min_kgm2 = min(vals), max_kgm2 = max(vals), sd_kgm2 = sd_models(vals),
         text = fmt_range(vals, digits = 2, unit = "kg N m-2"))
}))
cat("\n=== Change in N_thaw,cum, 2080-2099 vs 1995-2014, pan-Arctic mean (kg N m-2) ===\n")
print(map_numbers %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
write_csv(map_numbers, file.path(out_dir, "Nthaw_change_map_numbers.csv"))



# ------------------------------------------------------------
# 7. Figure: land-cover classes (biomes) and N depth profiles
#    (a) biome map of the study domain (60-90 N), as used for the thaw calculation
#    (b) N profile per biome: n_org,conc(i, z) = a_i + b_i * exp(-k_i * z)
#        (profile shape before scaling to N_org; used to distribute N with depth;
#         wetlands: uniform with depth)
# ------------------------------------------------------------

biome_cols <- c(Barren = "grey60", Taiga = "#3B6E4F", Tundra = "#C5D3C0", Wetlands = "#5E9EA6")
wetland_density <- 0.022   # uniform wetland n_org,conc for the plot only (kg N m-3); in the model: N_org / 3 m

# ---- (a) biome map ----
biome_polar <- project(biome, polar_crs, res = 10000, method = "near")   # 10 km grid
d_biome <- as.data.frame(biome_polar, xy = TRUE, na.rm = TRUE)
names(d_biome)[3] <- "code"
d_biome$Biome <- factor(biome_names[as.character(d_biome$code)], levels = names(biome_cols))

p_biome <- ggplot() +
  geom_raster(data = d_biome, aes(x = x, y = y, fill = Biome)) +
  geom_sf(data = coast_polar, fill = NA, colour = "grey20", linewidth = 0.1) +
  coord_sf(xlim = range(d_biome$x), ylim = range(d_biome$y), crs = polar_crs, expand = FALSE) +
  scale_fill_manual(values = biome_cols, name = NULL, drop = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 6) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.grid      = element_line(colour = "grey90", linewidth = 0.1),
        axis.text       = element_blank(),
        legend.position = "bottom",
        legend.key.size = unit(0.3, "cm"))

# ---- (b) depth profiles, 0 to max_depth (5 m) ----
z <- seq(0, max_depth, by = 0.01)
d_prof <- bind_rows(
  lapply(names(params), function(b) {
    p <- params[[b]]
    tibble(Biome = tools::toTitleCase(b), depth_m = z, density = p["a"] + p["b"] * exp(-p["k"] * z))
  }),
  tibble(Biome = "Wetlands", depth_m = z, density = wetland_density)
) %>%
  mutate(Biome = factor(Biome, levels = names(biome_cols)))

p_prof <- ggplot(d_prof, aes(x = density, y = depth_m, colour = Biome)) +
  geom_path(linewidth = 0.6) +
  scale_y_reverse(breaks = 0:max_depth, expand = c(0, 0)) +
  # x axis from 0 with a small margin: the barren profile (a = 0) goes to ~0 at depth and
  # would otherwise run along (and be cut off at) the left edge of the panel
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.05)),
                     labels = function(x) ifelse(x == 0, "0", format(x, trim = TRUE))) +   # "0", not "0.000"
  scale_colour_manual(values = biome_cols, guide = "none") +      # colours as in the map legend
  labs(x = expression(n[org*","*conc] ~ "(kg N m"^-3*")"), y = "Depth (m)") +
  theme_paper() +
  theme(plot.background = element_rect(fill = "white", colour = NA))

# ---- save each panel on its own, 8.5 x 6 cm ----
print(p_biome); print(p_prof)
save_paper(p_biome, file.path(fig_dir, "map_biomes"),          width = 8.5, height = 6)
save_paper(p_prof,  file.path(fig_dir, "N_profiles_by_biome"), width = 8.5, height = 6)

# ---- Figure 1 as one file (AGU revision: one file per figure): (a) biome map | (b) N profiles ----
#   the profile panel is narrower than the map (widths 1.5 : 1); the map keeps its size, the
#   figure is 14.2 cm wide (include at this size, e.g. \includegraphics{Fig1_biomes_profiles})
fig1_widths  <- c(1.5, 1)                     # biome map : N profiles
fig1_size_cm <- c(width = 14.2, height = 7)
fig1 <- ((p_biome + latlon_labels(polar_crs, size = 1.4, bold = latlon_bold, colour = latlon_colour,
                                  box = latlon_box)) | p_prof) +
  plot_layout(widths = fig1_widths) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 7, face = "bold"))
print(fig1)
save_paper(fig1, file.path(fig_supp_dir, "Fig1_biomes_profiles"),
           width = fig1_size_cm[["width"]], height = fig1_size_cm[["height"]], png = TRUE)

cat("\nDone. Tables in", out_dir, "| figures in", fig_main_dir, ",", fig_supp_dir, "and", fig_dir, "\n")