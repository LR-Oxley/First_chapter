# ============================================================
# N_mass_balance_models.R
#
# Mass-balance check for pan-Arctic N, 1850-2099, per SSP and CMIP6 model.
#
# Splits the N between the baseline (1850) ALD and 5 m into:
#   Frozen                           N5 - active-layer stock     (N_thaw_models.R)
#   Thawed, organic                  remaining organic pool      (4D_min_models.R)
#   Thawed, released as inorganic N  cumulative total inorganic N
#                                    = mineralised + pre-thaw inorganic (4D_min_models.R)
#
# 100 % = N5 - gap(1850), fixed per run, i.e. everything the model tracks.
# If no N is lost, the three parts add up to 100 % in every year
# (black line on the dashed line).
#
# Every model run is checked separately. The figures show, per SSP,
# the multi-model mean of each part, calculated from the individual
# model results (per model first: Pg N or %, 20-yr running mean;
# then mean across the models of that SSP).
#   SSP1-2.6, SSP2-4.5: Nor, MRI, MIROC6, FGOALS
#   SSP3-7.0, SSP5-8.5: Nor, MRI, MIROC6, FGOALS, E3SM
# Numbers for the text: mean [min, max] across models. Present-day / historical
# values: each model first averaged over its SSPs, then one value for all SSPs.
#
# Outputs: tables in analysis/N_mass_balance_models; figures in graphs/main_text (Fig_N_fate_PgN,
# Figure 5) and graphs/additional_graphs/N_mass_balance_models (all others):
#   N_mass_balance_per_model.csv                 annual values per model, Pg N
#   N_mass_balance_check_per_model.csv           drift statistics per SSP and model
#   N_thawed_share_for_text.csv                  numbers for the text, mean [min, max]
#   N_thawed_share_per_model.csv                 same, per model
#   N_mass_balance_<version>_<ssps>.csv          multi-model mean, as plotted
#   Fig_N_mass_balance_<version>_<ssps>.pdf      versions: percent_smooth20, PgN_annual
#   Fig_N_fate_PgN.pdf/.png                      paper figure (main text), section 10
#   table_supplementary_N_fate_percent.csv       supplementary table: share of each part (%),
#                                                mean [min, max] across models, section 10
#   table_supplementary_N_fate_percent_values.csv  same, as numbers (also in Pg N)
# ============================================================

suppressPackageStartupMessages({
  library(terra)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(zoo)
  library(patchwork)   # paper figures: spin-out panel above the other SSPs
})
source("R_scripts/config.R")
source("R_scripts/plot_style.R")

# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------
ssps       <- c("126", "245", "370", "585")
ssp_labels <- c("126" = "SSP1-2.6", "245" = "SSP2-4.5", "370" = "SSP3-7.0", "585" = "SSP5-8.5")

models_per_ssp <- list(
  "126" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "245" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "370" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM"),
  "585" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM")
)
model_labels <- c(Nor = "NorESM2-LM", MRI = "MRI-ESM2-0", MIROC6 = "MIROC6",
                  FGOALS = "FGOALS-f3-L", E3SM = "E3SM-1-0")

# thawed N stocks (N_thaw_models.R)
thaw_dir   <- thaw_data_dir
thawed_fmt <- "arctic_total_thawed_%s_60N_%s.nc"          # %s = SSP, %s = model

# mineralisation diagnostics (4D_min_models.R)
base_dir <- main_runs_dir
run_dir  <- function(m) file.path(base_dir, paste0(m, "_2perc_baseline"))
diag_fmt <- "arctic_monthly_diagnostics_w_temp%s_1850_2100.csv"   # %s = SSP

out_dir   <- analysis_folder("N_mass_balance_models")   # tables: analysis/N_mass_balance_models
extra_dir <- extra_fig_folder("N_mass_balance_models")  # additional figures

# TRUE: skip SSPs for which not all models have finished
require_complete <- TRUE

# column names in the diagnostics CSV (Methods notation, written by 4D_min_models.R)
col_min <- "N_min_pg_monthly"
col_pti <- "N_thaw_inorg_pg_monthly"
col_tot <- "N_inorg_pg_monthly"
col_org <- "N_thaw_org_pg"                 # end-of-year pool, repeated on every month of that year
# CSVs from earlier runs use the old column names; renamed on reading
legacy_cols <- c(mineralised_pg_monthly    = "N_min_pg_monthly",
                 pre_thaw_inorg_available  = "N_thaw_inorg_pg_monthly",
                 total_inorg_pg_monthly    = "N_inorg_pg_monthly",
                 organic_pool_remaining_pg = "N_thaw_org_pg")
rename_legacy <- function(df) {
  for (old in intersect(names(legacy_cols), names(df))) {
    if (!legacy_cols[[old]] %in% names(df)) names(df)[names(df) == old] <- legacy_cols[[old]]
  }
  df
}

first_year <- 1850
last_year  <- 2099
pd_period  <- c(1995, 2014)                # present day: last 20 years of the historical run
smooth_k   <- 20                           # running-mean window, years (centred)
plot_ssps  <- ssps                         # e.g. "585" for one SSP only (checks still run for all)

# figures only (the checks and csv tables use the unclipped values):
# TRUE = in years where the active layer is shallower than its 1850-1900 mean, N_thaw,cum and
#        so the thawed organic pool are slightly negative, and "Frozen" exceeds 100 %. These
#        thawed parts are shown as 0 and Frozen as the remainder, so every year adds up exactly
#        to the reference (dashed line). Applied per model, before the multi-model mean.
clip_display <- TRUE

# figure versions: unit = "percent" (of the reference) or "PgN"; smooth = 20-yr running mean or annual
fig_versions <- list(
  percent_smooth20 = list(unit = "percent", smooth = TRUE),
  PgN_annual       = list(unit = "PgN",     smooth = FALSE)
)

# N stock 0-5 m in the domain (Pg N), the same for all models (soil data, not z*)
# -> replace with your existing calculation; 55.95 Pg N is its current result
N5_Pg <- 55.95

part_levels <- c("frozen", "organic", "cum_total_inorg")
part_labels <- c("Frozen", "Thawed, organic", "Thawed, released as inorganic N")
part_colours <- c("Frozen"                          = "darkslategrey",
                  "Thawed, organic"                 = "#478a35",
                  "Thawed, released as inorganic N" = "#8c2d04")
# legend text (same order as part_levels): symbols instead of words
part_legend <- c(expression("Frozen"),
                 expression(italic(N)[thaw*","*org]),
                 expression(italic(N)[inorg]))

# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------
layer_years <- function(r) {
  tt <- terra::time(r)
  if (inherits(tt, c("Date", "POSIXt"))) return(as.integer(format(tt, "%Y")))
  if (is.numeric(tt) && !all(is.na(tt)))  return(as.integer(tt))
  as.integer(sub(".*?(\\d{4}).*", "\\1", names(r)))
}

roll   <- function(x) rollmean(x, smooth_k, fill = NA, align = "center")
sd_pop <- function(x) { x <- x[!is.na(x)]; if (length(x) < 2) NA_real_ else sqrt(mean((x - mean(x))^2)) }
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

# display version of the three parts (see clip_display): thawed parts >= 0, Frozen = remainder
clip_parts <- function(d) {
  if (!clip_display) return(d)
  d %>% mutate(organic         = pmax(organic, 0),
               cum_total_inorg = pmax(cum_total_inorg, 0),
               frozen          = top - organic - cum_total_inorg)
}

# panel labels (a), (b), ... for facets (AGU: lowercase letters)
#   from = NULL: letters only if there is more than one panel, starting at (a)
#   from = k:    letters always, starting at the k-th letter (for figures made of several plots)
letter_labeller <- function(n_panels, from = NULL) {
  if (is.null(from) && n_panels < 2) return("label_value")
  start <- if (is.null(from)) 1 else from
  as_labeller(function(x) paste0("(", letters[start + seq_along(x) - 1], ") ", x))
}

# y-axis label
y_lab_of <- function(unit) {
  if (unit == "percent") "Share of pan-Arctic N (%)"
  else                   "Pan-Arctic N (Pg N)"
}

thawed_path <- function(s, m) file.path(thaw_dir, sprintf(thawed_fmt, s, m))
diag_path   <- function(s, m) file.path(run_dir(m), sprintf(diag_fmt, s))

# ------------------------------------------------------------
# 3. Which runs are available?
# ------------------------------------------------------------
runs <- bind_rows(lapply(ssps, function(s)
  tibble(ssp = s, model = models_per_ssp[[s]]))) %>%
  mutate(ok = file.exists(thawed_path(ssp, model)) & file.exists(diag_path(ssp, model)))

missing <- runs %>% filter(!ok)
if (nrow(missing) > 0) {
  cat("Missing runs:\n"); print(missing %>% select(ssp, model))
}
if (require_complete) {
  incomplete <- unique(missing$ssp)
  if (length(incomplete) > 0) cat("Skipping incomplete SSPs:", ssp_labels[incomplete], "\n")
  runs <- runs %>% filter(!ssp %in% incomplete)
}
runs <- runs %>% filter(ok)
if (nrow(runs) == 0) stop("No complete runs found: check thaw_dir and base_dir.")

ssps      <- intersect(ssps, unique(runs$ssp))
plot_ssps <- intersect(plot_ssps, ssps)

# ------------------------------------------------------------
# 4. Annual mass balance per SSP and model (Pg N)
# ------------------------------------------------------------
mass_balance_run <- function(s, m) {
  
  # active-layer N stock (thaw script)
  r <- rast(thawed_path(s, m))
  thawed <- tibble(Year  = layer_years(r),
                   stock = global(r * cellSize(r[[1]], unit = "m"), "sum", na.rm = TRUE)[, 1] / 1e12)
  
  # cumulative inorganic fluxes and end-of-year organic pool (mineralisation model)
  flux <- read_csv(diag_path(s, m), show_col_types = FALSE) %>%
    rename_legacy() %>%
    arrange(Year, Month) %>%
    group_by(Year) %>%
    summarise(mineralised    = sum(.data[[col_min]], na.rm = TRUE),
              pre_thaw_inorg = sum(.data[[col_pti]], na.rm = TRUE),
              total_inorg    = sum(.data[[col_tot]], na.rm = TRUE),
              organic        = first(.data[[col_org]]),        # end-of-year pool (same value in all months)
              .groups = "drop") %>%
    arrange(Year) %>%
    mutate(across(c(mineralised, pre_thaw_inorg, total_inorg), cumsum, .names = "cum_{.col}"))
  
  thawed %>%
    left_join(flux, by = "Year") %>%
    filter(Year >= first_year, Year <= last_year, !is.na(organic)) %>%
    arrange(Year) %>%
    mutate(
      SSP          = ssp_labels[[s]],
      Model        = m,
      frozen       = N5_Pg - stock,
      inorg_check  = cum_total_inorg - (cum_mineralised + cum_pre_thaw_inorg),   # should be 0
      thawed_model = organic + cum_total_inorg,
      gap          = stock - thawed_model,                                        # N not tracked by the model
      drift        = gap - first(gap),                                            # should stay ~0
      reference    = N5_Pg - first(gap)                                           # 100 %
    )
}

mb <- bind_rows(lapply(seq_len(nrow(runs)), function(i) {
  cat("Reading", ssp_labels[[runs$ssp[i]]], runs$model[i], "\n")
  mass_balance_run(runs$ssp[i], runs$model[i])
}))
write_csv(mb, file.path(out_dir, "N_mass_balance_per_model.csv"))

# ------------------------------------------------------------
# 5. Checks per model run (annual values, unsmoothed)
# ------------------------------------------------------------
cat("\nInorganic check (total - mineralised - pre-thaw), max |value| [Pg N]:",
    signif(max(abs(mb$inorg_check), na.rm = TRUE), 2), "\n\n")

check <- mb %>%
  group_by(SSP, Model) %>%
  summarise(reference_PgN   = round(first(reference), 1),
            gap_1850_PgN    = round(first(gap), 2),
            sd_drift_PgN    = round(sd(drift), 2),
            max_drift_PgN   = round(max(abs(drift)), 2),
            trend_per_100yr = round(100 * coef(lm(drift ~ Year))[2], 2),
            end_drift_pct   = round(100 * last(drift) / first(reference), 2),
            .groups = "drop")
print(check, n = Inf)
write_csv(check, file.path(out_dir, "N_mass_balance_check_per_model.csv"))

# ------------------------------------------------------------
# 6. Numbers for the text: thawed share of the reference
#    present day (1995-2014) and end of century (2080-2099),
#    per model, then mean [min, max] across models per SSP;
#    present-day / historical quantities: one value for all SSPs
# ------------------------------------------------------------
thaw_per_model <- mb %>%
  mutate(thawed_PgN = reference - frozen,                 # = organic + cum_total_inorg (+ drift)
         thawed_pct = 100 * thawed_PgN / reference,
         frozen_pct = 100 * frozen / reference) %>%
  group_by(SSP, Model) %>%
  summarise(
    reference_PgN         = first(reference),
    frozen_pct_min_1850_1980 = min(frozen_pct[Year <= 1980]),
    frozen_pct_max_1850_1980 = max(frozen_pct[Year <= 1980]),
    thawed_pct_1995_2014  = mean(thawed_pct[Year >= pd_period[1] & Year <= pd_period[2]]),
    thawed_PgN_1995_2014  = mean(thawed_PgN[Year >= pd_period[1] & Year <= pd_period[2]]),
    thawed_pct_2080_2099  = mean(thawed_pct[Year >= 2080 & Year <= 2099]),
    thawed_PgN_2080_2099  = mean(thawed_PgN[Year >= 2080 & Year <= 2099]),
    .groups = "drop") %>%
  mutate(newly_thawed_PgN = thawed_PgN_2080_2099 - thawed_PgN_1995_2014)
write_csv(thaw_per_model, file.path(out_dir, "N_thawed_share_per_model.csv"))

present_quantities <- c("reference_PgN", "frozen_pct_min_1850_1980", "frozen_pct_max_1850_1980",
                        "thawed_pct_1995_2014", "thawed_PgN_1995_2014")
thaw_long <- thaw_per_model %>%
  pivot_longer(-c(SSP, Model), names_to = "quantity")
thaw_long <- bind_rows(
  thaw_long %>% filter(!quantity %in% present_quantities),
  thaw_long %>% filter(quantity %in% present_quantities) %>%      # one value for all SSPs:
    group_by(Model, quantity) %>%                                  # each model averaged over its SSPs
    summarise(value = mean(value), .groups = "drop") %>%
    mutate(SSP = "All SSPs (historical)")
)
thaw_numbers <- thaw_long %>%
  group_by(SSP, quantity) %>%
  summarise(n_models = n(), mean = mean(value), min = min(value), max = max(value),
            sd = sd_pop(value), text = fmt_range(value, digits = 1), .groups = "drop")
print(thaw_numbers %>% select(SSP, quantity, n_models, text), n = Inf)
write_csv(thaw_numbers, file.path(out_dir, "N_thawed_share_for_text.csv"))

pd <- thaw_numbers %>% filter(quantity %in% c("thawed_pct_1995_2014", "thawed_PgN_1995_2014"))
cat("\nPresent day (1995-2014), thawed:",
    pd$text[pd$quantity == "thawed_pct_1995_2014"], "% (",
    pd$text[pd$quantity == "thawed_PgN_1995_2014"], "Pg N )\n")

# ------------------------------------------------------------
# 7. Figure data: per model (% or Pg N, smoothed or annual),
#    then multi-model mean per SSP and year
# ------------------------------------------------------------
make_fig_data <- function(unit, smooth) {
  d <- mb %>%
    filter(SSP %in% ssp_labels[plot_ssps]) %>%
    group_by(SSP, Model) %>%
    arrange(Year, .by_group = TRUE)
  
  if (smooth) {
    d <- d %>%
      mutate(across(all_of(part_levels), roll)) %>%                    # 20-yr running mean, Pg N
      filter(!is.na(frozen))                                            # drops the first/last ~10 yr
  }
  
  d %>%
    mutate(scale = if (unit == "percent") 100 / reference else 1,      # Pg N -> % (or keep Pg N)
           across(all_of(part_levels), ~ .x * scale),
           top   = reference * scale) %>%                                # dashed line: 100 % or reference
    clip_parts() %>%                                                    # per model (clip_display)
    mutate(total = frozen + organic + cum_total_inorg) %>%              # black line: should equal top
    group_by(SSP, Year) %>%                                             # multi-model mean
    summarise(n_models = n(),
              across(c(all_of(part_levels), top, total), mean),
              .groups = "drop") %>%
    mutate(SSP = factor(SSP, levels = unname(ssp_labels[plot_ssps])))
}

# ------------------------------------------------------------
# 8. Figure
# ------------------------------------------------------------
plot_mb <- function(d, unit, smooth) {
  
  d_long <- d %>%
    select(SSP, Year, all_of(part_levels)) %>%
    pivot_longer(-c(SSP, Year), names_to = "part", values_to = "value") %>%
    mutate(part = factor(part, levels = part_levels, labels = part_labels))
  
  # labels at the last plotted year
  last_plot_year <- max(d_long$Year)
  lab_fmt <- if (unit == "percent") "%.1f %%" else "%.1f Pg N"
  labs_df <- d_long %>%
    filter(Year == last_plot_year) %>%
    arrange(SSP, part) %>%
    group_by(SSP) %>%
    mutate(ymax  = cumsum(value),
           ymid  = ymax - value / 2,
           label = sprintf(lab_fmt, value)) %>%
    ungroup()
  
  y_max <- max(d$top, d$total, na.rm = TRUE)
  y_lab <- y_lab_of(unit)
  
  p <- ggplot(d_long, aes(Year, value, fill = part)) +
    geom_area(position = position_stack(reverse = TRUE), colour = NA) +
    geom_vline(xintercept = seq(1900, 2050, by = 50), colour = "white", linewidth = 0.2, alpha = 0.6) +
    geom_vline(xintercept = 2015, linetype = "dashed", colour = "black", linewidth = 0.3) +
    geom_line(data = d, aes(Year, top), inherit.aes = FALSE, linetype = "dashed", linewidth = 0.3) +
    geom_line(data = d, aes(Year, total), inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = labs_df, aes(x = last_plot_year + 2, y = ymid, label = label, colour = part),
              hjust = 0, size = 1.8, show.legend = FALSE) +
    scale_fill_manual(values = part_colours, labels = part_legend, name = "") +
    scale_colour_manual(values = part_colours) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = c(first_year, last_year), ylim = c(0, y_max), clip = "off") +
    labs(x = "Year", y = y_lab) +
    theme_paper() +
    theme(legend.position = "bottom",
          plot.margin     = margin(5, 45, 5, 5))
  
  if (length(plot_ssps) > 1) {
    p <- p + facet_wrap(~SSP, ncol = 2, labeller = letter_labeller(length(plot_ssps))) +
      theme(strip.text    = element_text(size = 6, face = "bold"),
            panel.spacing = unit(1, "cm"))
    size <- c(15, 11)
  } else {
    p <- p + labs(title = ssp_labels[[plot_ssps]]) +
      theme(plot.title  = element_text(size = 6, face = "bold"),
            legend.text = element_text(size = 6))
    size <- c(8.5, 7)
  }
  list(plot = p, size = size)
}

# ------------------------------------------------------------
# 9. Both versions: 20-yr smoothed in %, annual in Pg N
# ------------------------------------------------------------
ssp_tag <- paste(plot_ssps, collapse = "_")

for (v in names(fig_versions)) {
  unit   <- fig_versions[[v]]$unit
  smooth <- fig_versions[[v]]$smooth
  
  d <- make_fig_data(unit, smooth)
  write_csv(d %>% select(SSP, Year, n_models, all_of(part_levels), total, top),
            file.path(out_dir, paste0("N_mass_balance_", v, "_", ssp_tag, ".csv")))
  
  fig <- plot_mb(d, unit, smooth)
  print(fig$plot)
  save_paper(fig$plot, file.path(extra_dir, paste0("Fig_N_mass_balance_", v, "_", ssp_tag)),
             width = fig$size[1], height = fig$size[2])
  cat("Saved", v, "\n")
}

cat("\nMass-balance check done. Tables in", out_dir, "\n")
# ============================================================
# 10. Combined figure: N fate 1850-2099 for all SSPs, and for
#     SSP1-2.6 (spin_ssps) continued beyond 2099 with the organic N spin-out
#
# After 2099 (spin-out, organic_N_spinout.R): no further thaw, so
#   Frozen                           stays at its 2099 value
#   Thawed, organic                  = organic(2099) * remaining fraction(t)
#   Thawed, released as inorganic N  = inorganic(2099) + organic(2099) * (1 - remaining fraction(t))
# The remaining fraction is taken per model from its own spin-out, applied
# to its own 2099 state, then averaged across the models (as for 1850-2099).
# A model whose spin-out has stopped (99.9 % mineralised) keeps its last value.
#
# x axis of the spin-out panel: 1850-2099 linear; after 2099 contracted:
#   x = 2099 + c * log10(1 + t / t0),  t = years after 2099
# with slope 1 at 2099 (no kink) and the spin-out squeezed into
# post_frac x the width of 1850-2099. The other SSPs end in 2099.
#
# Outputs: Fig_N_fate_with_spinout_<unit>_<ssps>.pdf/.png, N_fate_with_spinout_<unit>_<ssps>.csv
#
# Paper figure (main text, AGU): Fig_N_fate_PgN (Pg N), (a) SSP1-2.6 with the
# spin-out on top, (b)-(d) SSP2-4.5, SSP3-7.0, SSP5-8.5 below, one shared legend.
# Supplementary table instead of a % figure: table_supplementary_N_fate_percent.csv
#   share of each part (%) in 2099 per SSP, and at the end of the SSP1-2.6 spin-out
# ============================================================
make_combined <- TRUE
spin_ssps     <- "126"          # SSPs with the extended axis (only SSP1-2.6 has spin-out runs)

# spin-out results (organic_N_spinout.R); where 4D_min_models.R wrote them
spin_base <- ext_runs_dir
spin_file <- function(s, m) file.path(spin_base, paste0(m, "_2perc_baseline"), paste0("spinout_", s),
                                      paste0("spinout_remaining_organic_N_", s, "_", m, ".csv"))

combined_units  <- c("percent", "PgN")
smooth_hist     <- FALSE        # TRUE: 20-yr running mean for 1850-2099 (partial windows at the ends)
post_frac       <- 0.6          # width of the spin-out part relative to 1850-2099
spin_max_years  <- NA           # years after 2099 to show; NA = until the longest spin-out ends
post_breaks     <- c(2200, 2500, 3000, 5000, 10000, 20000, 50000)
hist_breaks     <- seq(1850, 2100, by = 50)

# paper figure: file name per unit (main text in Pg N); the % values are in the
# supplementary table. Add  percent = "FigS_N_fate_percent"  to also save the % version.
paper_fig_names <- c(PgN = "Fig_N_fate_PgN")
paper_fig_size  <- c(width = 16.5, height = 12)

# slide figures (one file per SSP): identical size and position of the 1850-2099 part;
# SSP1-2.6 also as a second, wider version with the spin-out appended on the right,
# so it can be revealed as a later build on the slide
make_slide_figs <- TRUE
slide_ssps      <- c("126", "370")
slide_panel_w   <- 9            # cm, width of the 1850-2099 part of the panel (same in all slide figures)
slide_panel_h   <- 6            # cm, panel height (same in all slide figures)

if (make_combined) {
  
  # ---- spin-out remaining fraction per model (spin_ssps only) ----
  spin_runs <- runs %>% filter(ssp %in% intersect(spin_ssps, plot_ssps)) %>%
    mutate(spin_ok = file.exists(spin_file(ssp, model)))
  if (any(!spin_runs$spin_ok)) {
    cat("\nMissing spin-outs (these models end in 2099):\n")
    print(spin_runs %>% filter(!spin_ok) %>% select(ssp, model))
  }
  spin_runs <- spin_runs %>% filter(spin_ok)
  if (nrow(spin_runs) == 0) stop("No spin-out files found under ", spin_base)
  
  spin <- bind_rows(lapply(seq_len(nrow(spin_runs)), function(i) {
    read_csv(spin_file(spin_runs$ssp[i], spin_runs$model[i]), show_col_types = FALSE) %>%
      arrange(years_after) %>%
      transmute(SSP = ssp_labels[[spin_runs$ssp[i]]], Model = spin_runs$model[i],
                years_after, frac = remaining_net_Pg / first(remaining_net_Pg))
  }))
  
  t_max <- if (is.na(spin_max_years)) max(spin$years_after) else spin_max_years
  
  spin <- spin %>%
    group_by(SSP) %>%
    complete(Model, years_after = 0:t_max) %>%              # same length for all models
    group_by(SSP, Model) %>%
    arrange(years_after, .by_group = TRUE) %>%
    fill(frac, .direction = "down") %>%                     # stopped runs keep their last value
    ungroup() %>%
    filter(years_after > 0, years_after <= t_max)
  
  # ---- 1850-2099 per model, all SSPs ----
  hist <- mb %>%
    filter(SSP %in% ssp_labels[plot_ssps]) %>%
    group_by(SSP, Model) %>%
    arrange(Year, .by_group = TRUE)
  if (smooth_hist) {
    hist <- hist %>%
      mutate(across(all_of(part_levels),
                    ~ zoo::rollapply(.x, smooth_k, mean, partial = TRUE, align = "center")))
  }
  hist <- hist %>% ungroup() %>% select(SSP, Model, Year, reference, all_of(part_levels))
  
  # in the spin-out SSPs, keep only models with a spin-out, so the mean is
  # the same set of models before and after 2099
  hist <- hist %>%
    filter(!(SSP %in% ssp_labels[spin_ssps]) |
             paste(SSP, Model) %in% paste(ssp_labels[spin_runs$ssp], spin_runs$model))
  
  # ---- after 2099 per model: start from each model's 2099 state ----
  end_state <- hist %>%
    filter(Year == last_year) %>%
    select(SSP, Model, reference, frozen0 = frozen, org0 = organic, inorg0 = cum_total_inorg)
  
  post <- spin %>%
    inner_join(end_state, by = c("SSP", "Model")) %>%
    mutate(Year            = last_year + years_after,
           frozen          = frozen0,
           organic         = org0 * frac,
           cum_total_inorg = inorg0 + org0 * (1 - frac)) %>%
    select(SSP, Model, Year, reference, all_of(part_levels))
  
  per_model <- bind_rows(hist, post)
  
  # ---- supplementary table: share of the tracked N in each part (%) ----
  # per model (unclipped values, as all numbers for the text), then mean [min, max]
  # across the models of each SSP; in 2099 for all SSPs, and at the end of the
  # spin-out for SSP1-2.6. The three parts add up to ~100 % per model.
  spin_end_year <- last_year + t_max
  fate_table_vals <- per_model %>%
    filter(Year %in% c(last_year, spin_end_year)) %>%
    pivot_longer(all_of(part_levels), names_to = "part", values_to = "Pg") %>%
    mutate(pct  = 100 * Pg / reference,
           Time = ifelse(Year == last_year, as.character(last_year),
                         paste0("End of spin-out (", spin_end_year, ")")),
           part = factor(part, levels = part_levels, labels = part_labels),
           SSP  = factor(SSP, levels = unname(ssp_labels))) %>%
    group_by(SSP, Time, Year, part) %>%
    summarise(n_models = n(),
              pct_mean = mean(pct), pct_min = min(pct), pct_max = max(pct),
              Pg_mean  = mean(Pg),  Pg_min  = min(Pg),  Pg_max  = max(Pg),
              pct_text = fmt_range(pct, digits = 1),
              .groups = "drop") %>%
    arrange(Year, SSP, part)
  write_csv(fate_table_vals %>% select(-pct_text),
            file.path(out_dir, "table_supplementary_N_fate_percent_values.csv"))
  
  fate_table <- fate_table_vals %>%
    select(SSP, Time, n_models, part, pct_text) %>%
    pivot_wider(names_from = part, values_from = pct_text)
  write_csv(fate_table, file.path(out_dir, "table_supplementary_N_fate_percent.csv"))
  cat("\nSupplementary table: share of the tracked N in each part (%), mean [min, max]\n")
  print(fate_table, width = Inf)
  
  # ---- contracted x axis after 2099 ----
  post_span <- post_frac * (last_year - first_year)
  # c and t0 with c * log10(1 + t_max / t0) = post_span and slope c / (ln10 * t0) = 1
  f_t0 <- function(t0) t0 * log(10) * log10(1 + t_max / t0) - post_span
  t0   <- uniroot(f_t0, c(1e-6, 1e7))$root
  c_x  <- t0 * log(10)
  x_of <- function(year) ifelse(year <= last_year, year,
                                last_year + c_x * log10(1 + pmax(year - last_year, 0) / t0))
  
  x_brk <- c(hist_breaks, post_breaks[post_breaks <= last_year + t_max & post_breaks > last_year + 1])
  x_lab <- as.character(x_brk)
  
  ssp_tag_c <- paste(plot_ssps, collapse = "_")
  
  for (unit in combined_units) {
    
    d <- per_model %>%
      mutate(scale = if (unit == "percent") 100 / reference else 1,
             across(all_of(part_levels), ~ .x * scale),
             top   = reference * scale) %>%
      clip_parts() %>%                                          # per model (clip_display)
      mutate(total = frozen + organic + cum_total_inorg) %>%
      group_by(SSP, Year) %>%                                   # multi-model mean
      summarise(n_models = n(), across(c(all_of(part_levels), top, total), mean), .groups = "drop") %>%
      mutate(x   = x_of(Year),
             SSP = factor(SSP, levels = unname(ssp_labels[plot_ssps])))
    
    write_csv(d, file.path(out_dir, paste0("N_fate_with_spinout_", unit, "_", ssp_tag_c, ".csv")))
    
    d_long <- d %>%
      select(SSP, Year, x, all_of(part_levels)) %>%
      pivot_longer(all_of(part_levels), names_to = "part", values_to = "value") %>%
      mutate(part = factor(part, levels = part_levels, labels = part_labels))
    
    # labels at the last year of each panel (2099, or end of the spin-out)
    lab_fmt <- if (unit == "percent") "%.1f %%" else "%.1f Pg N"
    labs_df <- d_long %>%
      group_by(SSP) %>%
      filter(Year == max(Year)) %>%
      arrange(part, .by_group = TRUE) %>%
      mutate(ymid = cumsum(value) - value / 2, label = sprintf(lab_fmt, value),
             x_lab = x + 0.02 * (x - first_year)) %>%
      ungroup() %>%
      filter(value > 0.02 * max(d$top))                        # skip labels on very thin bands
    
    # labels at 2099, left of the line where the spin-out starts (spin-out panels only):
    # inside the band in white; bands too thin for text get the label above the stack
    labs_2099 <- d_long %>%
      filter(Year == last_year, SSP %in% unique(d$SSP[d$Year > last_year])) %>%
      group_by(SSP) %>%
      arrange(part, .by_group = TRUE) %>%
      mutate(ymid  = cumsum(value) - value / 2,
             label = sprintf(lab_fmt, value),
             thin  = value < 0.06 * max(d$top),
             y_pos = ifelse(thin, sum(value) - 0.02 * max(d$top) - 0.04 * max(d$top) * (cumsum(thin) - 1), ymid)) %>%   # thin bands: just below the top line
      ungroup() %>%
      mutate(x_pos = last_year - 0.01 * (last_year - first_year))
    
    # line where the spin-out starts (spin-out panels only)
    spin_line <- d %>% filter(Year > last_year) %>% distinct(SSP) %>% mutate(x = last_year)
    # white grid lines at the ticks of the contracted axis (spin-out panels only)
    post_lines <- tidyr::crossing(distinct(spin_line, SSP),
                                  x = x_of(x_brk[x_brk > last_year + 1]))
    
    y_max <- max(d$top, d$total, na.rm = TRUE)               # same y axis in all figures
    y_lab <- y_lab_of(unit)
    
    # one figure for a subset of SSPs; one row of panels
    #   letters_from: first panel letter (NULL = letters only if there are several panels)
    plot_fate <- function(ssp_sel, letters_from = NULL) {
      sel <- unname(ssp_labels[ssp_sel])
      p <- ggplot(filter(d_long, SSP %in% sel), aes(x, value, fill = part)) +
        geom_area(position = position_stack(reverse = TRUE), colour = NA) +
        geom_vline(xintercept = seq(1900, 2050, by = 50), colour = "white", linewidth = 0.2, alpha = 0.6) +
        geom_vline(data = filter(post_lines, SSP %in% sel), aes(xintercept = x),
                   colour = "white", linewidth = 0.2, alpha = 0.6) +
        geom_vline(xintercept = 2015, linetype = "dashed", colour = "black", linewidth = 0.3) +
        geom_vline(data = filter(spin_line, SSP %in% sel), aes(xintercept = x),
                   colour = "white", linewidth = 0.2, alpha = 0.6) +     # 2100: start of the spin-out
        geom_line(data = filter(d, SSP %in% sel), aes(x, top), inherit.aes = FALSE,
                  linetype = "dashed", linewidth = 0.3) +
        geom_line(data = filter(d, SSP %in% sel), aes(x, total), inherit.aes = FALSE, linewidth = 0.3) +
        geom_text(data = filter(labs_2099, SSP %in% sel, !thin), aes(x = x_pos, y = y_pos, label = label),
                  inherit.aes = FALSE, hjust = 1, size = 1.8, colour = "white") +
        geom_text(data = filter(labs_2099, SSP %in% sel, thin), aes(x = x_pos, y = y_pos, label = label),
                  inherit.aes = FALSE, hjust = 1, vjust = 1, size = 1.8, colour = "white") +
        geom_text(data = filter(labs_df, SSP %in% sel), aes(x = x_lab, y = ymid, label = label, colour = part),
                  hjust = 0, size = 1.8, show.legend = FALSE) +
        scale_fill_manual(values = part_colours, labels = part_legend, name = "") +
        scale_colour_manual(values = part_colours) +
        scale_x_continuous(breaks = x_of(x_brk), labels = x_lab, expand = c(0, 0)) +
        scale_y_continuous(expand = c(0, 0)) +
        coord_cartesian(ylim = c(0, y_max), clip = "off") +
        facet_wrap(~SSP, nrow = 1, scales = "free_x",
                   labeller = letter_labeller(length(ssp_sel), from = letters_from)) +
        labs(x = "Year", y = y_lab) +
        theme_paper() +
        theme(legend.position = "bottom",
              axis.title      = element_text(size = 7),                       # axis titles
              axis.text.y     = element_text(size = 6),                       # tick labels
              axis.text.x     = element_text(size = 6, angle = 45, hjust = 1),
              strip.text      = element_text(size = 6, face = "bold"),
              panel.spacing   = unit(0.9, "cm"),
              plot.margin     = margin(5, 45, 5, 5))      # room for the end labels
      p
    }
    
    ext_ssps   <- intersect(spin_ssps, plot_ssps)                      # extended axis (SSP1-2.6)
    other_ssps <- setdiff(plot_ssps, ext_ssps)                         # 1850-2099 only
    
    # (a) SSP1-2.6 with the spin-out: one wide panel
    if (length(ext_ssps) > 0) {
      p_ext <- plot_fate(ext_ssps)
      print(p_ext)
      save_paper(p_ext, file.path(extra_dir, paste0("Fig_N_fate_with_spinout_", unit, "_",
                                                    paste(ext_ssps, collapse = "_"))),
                 width = 15, height = 7)
    }
    
    # (b) the other SSPs, 1850-2099: one row together, and each on its own
    if (length(other_ssps) > 0) {
      p_oth <- plot_fate(other_ssps)
      print(p_oth)
      save_paper(p_oth, file.path(extra_dir, paste0("Fig_N_fate_", unit, "_",
                                                    paste(other_ssps, collapse = "_"))),
                 width = 15, height = 6)
      for (s in other_ssps) {
        save_paper(plot_fate(s), file.path(extra_dir, paste0("Fig_N_fate_", unit, "_", s)),
                   width = 8.5, height = 6)
      }
    }
    # (b2) paper figure: (a) SSP1-2.6 with the spin-out | (b)-(d) the other SSPs, one file,
    #      one shared legend; Pg N for the main text, % for the supplement
    if (length(ext_ssps) > 0 && length(other_ssps) > 0 && unit %in% names(paper_fig_names)) {
      p_paper <- (plot_fate(ext_ssps, letters_from = 1) /
                    plot_fate(other_ssps, letters_from = length(ext_ssps) + 1)) +
        plot_layout(guides = "collect") &
        theme(legend.position = "bottom")
      print(p_paper)
      paper_dir <- if (unit == "PgN") fig_main_dir else extra_dir          # main text: Pg N (Figure 5); % version: additional
      save_paper(p_paper, file.path(paper_dir, paper_fig_names[[unit]]),
                 width = paper_fig_size[["width"]], height = paper_fig_size[["height"]], png = TRUE)
    }
    
    # (c) slide figures: one file per SSP; the 1850-2099 part has exactly the same size in all
    #     of them. The spin-out version only adds width on the right (factor 1 + post_frac),
    #     so it can be placed over the 1850-2099 version (aligned top left, same scale).
    if (make_slide_figs) {
      slide_dir  <- file.path(extra_dir, "slides")
      dir.create(slide_dir, showWarnings = FALSE)
      x_end_ext  <- x_of(last_year + t_max)
      ext_factor <- (x_end_ext - first_year) / (last_year - first_year)      # width of spin-out version
      
      slide_fig <- function(s, with_spin) {
        sel <- unname(ssp_labels[s])
        dl  <- d_long %>% filter(SSP == sel, with_spin | Year <= last_year)
        hj  <- if (with_spin) 0.5 / ext_factor else 0.5                     # centre title on 1850-2099
        
        # labels at the right end: end of the spin-out, or 2099
        lab_end <- dl %>%
          filter(Year == max(Year)) %>%
          arrange(part) %>%
          mutate(ymid  = cumsum(value) - value / 2,
                 label = sprintf(lab_fmt, value),
                 x_lab = x + 0.015 * (x - first_year)) %>%
          filter(value > 0.02 * max(d$top))
        
        brks <- if (with_spin) x_brk else hist_breaks[hist_breaks <= last_year]
        
        p <- ggplot(dl, aes(x, value, fill = part)) +
          geom_area(position = position_stack(reverse = TRUE), colour = NA) +
          geom_vline(xintercept = seq(1900, 2050, by = 50), colour = "white", linewidth = 0.3, alpha = 0.6) +
          geom_vline(xintercept = 2015, linetype = "dashed", colour = "black", linewidth = 0.4) +
          geom_text(data = lab_end, aes(x = x_lab, y = ymid, label = label, colour = part),
                    hjust = 0, size = 3.2, show.legend = FALSE) +
          scale_fill_manual(values = part_colours, labels = part_legend, name = "") +
          scale_colour_manual(values = part_colours) +
          scale_x_continuous(breaks = x_of(brks), labels = brks, expand = c(0, 0)) +
          scale_y_continuous(expand = c(0, 0)) +
          coord_cartesian(xlim = c(first_year, if (with_spin) x_end_ext else last_year),
                          ylim = c(0, y_max), clip = "off") +
          labs(x = "Year", y = y_lab, title = sel) +
          theme_paper() +
          theme(plot.title           = element_text(size = 12, face = "bold", hjust = hj),
                axis.title           = element_text(size = 11),
                axis.title.x         = element_text(size = 11, hjust = hj),
                axis.text            = element_text(size = 9),
                axis.text.x          = element_text(size = 9, angle = 45, hjust = 1),
                legend.text          = element_text(size = 10),
                legend.position      = "bottom",
                legend.justification = "left",                              # legend does not move
                plot.margin          = margin(5, 70, 5, 5))                 # room for the end labels
        
        if (with_spin) {
          p <- p +
            geom_vline(xintercept = last_year, colour = "white", linewidth = 0.4) +       # start of spin-out
            geom_vline(xintercept = x_of(x_brk[x_brk > last_year + 1]),
                       colour = "white", linewidth = 0.3, alpha = 0.6)
        }
        
        # fix the panel size, so the 1850-2099 part is identical in all slide figures
        g  <- ggplotGrob(p)
        pc <- unique(g$layout$l[g$layout$name == "panel"])
        pr <- unique(g$layout$t[g$layout$name == "panel"])
        g$widths[pc]  <- unit(slide_panel_w * if (with_spin) ext_factor else 1, "cm")
        g$heights[pr] <- unit(slide_panel_h, "cm")
        ab <- unique(g$layout$t[g$layout$name == "axis-b"])                   # same x-axis height in all
        g$heights[ab] <- unit(1.1, "cm")                                      # (labels like 10000 are taller)
        
        grDevices::pdf(NULL)
        W <- sum(grid::convertWidth(g$widths,  "cm", valueOnly = TRUE))
        H <- sum(grid::convertHeight(g$heights, "cm", valueOnly = TRUE))
        grDevices::dev.off()
        
        f <- file.path(slide_dir, paste0("Fig_N_fate_slide_", unit, "_", s, if (with_spin) "_spinout" else ""))
        ggsave(paste0(f, ".pdf"), g, width = W, height = H, units = "cm")
        ggsave(paste0(f, ".png"), g, width = W, height = H, units = "cm", dpi = 300, bg = "white")
        cat(sprintf("  slide figure %s: %.2f x %.2f cm\n", basename(f), W, H))
      }
      
      for (s in intersect(slide_ssps, plot_ssps)) {
        slide_fig(s, with_spin = FALSE)                                      # 1850-2099, all slide SSPs
        if (s %in% ext_ssps) slide_fig(s, with_spin = TRUE)                  # + spin-out (SSP1-2.6)
      }
    }
    
    cat("Saved combined figures (", unit, ")\n")
  }
}

cat("\nDone. Tables in", out_dir, "| paper figure in", fig_main_dir, "| other figures in", extra_dir, "\n")
