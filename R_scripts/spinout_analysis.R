# ============================================================
# analysis_spinout.R
#
# Multi-model mean of the spin-out of the organic pool N_thaw,org after 2099:
# one decreasing curve per SSP.
#
# Reads the per-model spin-out results written by R_scripts/organic_N_spinout.R
# (sourced at the end of 4D_min_extended.R):
#   <base_dir>/<model>_2perc_baseline/spinout_<ssp>/spinout_remaining_organic_N_<ssp>_<model>.csv
#   SSP1-2.6, SSP2-4.5: Nor, MRI, MIROC6, FGOALS
#   SSP3-7.0, SSP5-8.5: Nor, MRI, MIROC6, FGOALS, E3SM
#
# Per SSP and year after 2099:
#   remaining N_thaw,org (Pg N) = mean across models  [min, max]
#   remaining share (%)         = mean remaining Pg / mean 2099 pool
#   N_min (Tg N yr-1)           = year-to-year decrease of the mean pool
# The years until 50/90/95 % of the 2099 pool is mineralised are given
# for the mean curve and as mean [min, max] of the per-model values.
#
# Each model run stops once 99.9 % of its pool is mineralised, so runs
# have different lengths. After a run has stopped, its last value is
# carried forward (< 0.1 % of its 2099 pool, negligible for the mean).
#
# Outputs: tables in analysis/analysis_spinout, figures in graphs/additional_graphs/analysis_spinout:
#   spinout_mean_per_ssp.csv           annual mean curve per SSP
#   spinout_times_per_model.csv        years to 50/90/95 % per model
#   spinout_times_mean.csv             same, mean [min, max] and from the mean curve
#   Fig_spinout_remaining_mean.pdf     % of the 2099 pool remaining, one line per SSP
#   Fig_spinout_remaining_mean_PgN.pdf same in Pg N
#   Fig_spinout_flux_mean.pdf          N_min of the remaining pool, Tg N yr-1
#
# Run after 4D_min_extended.R (all models of the SSP).
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

source("R_scripts/plot_style.R")      # ssp_colors, theme_paper(), save_paper()
source("R_scripts/config.R")
# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------
base_dir <- ext_runs_dir   # out_base of 4D_min_extended.R
run_dir  <- function(m) file.path(base_dir, paste0(m, "_2perc_baseline"))
spin_file <- function(s, m) file.path(run_dir(m), paste0("spinout_", s),
                                      paste0("spinout_remaining_organic_N_", s, "_", m, ".csv"))

out_dir   <- analysis_folder("analysis_spinout")    # tables: analysis/analysis_spinout
extra_dir <- extra_fig_folder("analysis_spinout")   # figures (not in the paper)

ssps <- c("126")                  # spin-out runs exist for SSP1-2.6 only
ssp_labels <- c("126" = "SSP1-2.6", "245" = "SSP2-4.5", "370" = "SSP3-7.0", "585" = "SSP5-8.5")

models_per_ssp <- list(
  "126" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "245" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "370" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM"),
  "585" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM")
)
model_labels <- c(Nor = "NorESM2-LM", MRI = "MRI-ESM2-0", MIROC6 = "MIROC6",
                  FGOALS = "FGOALS-f3-L", E3SM = "E3SM-1-0")

require_complete <- TRUE          # TRUE: skip SSPs for which not all models have a spin-out
report_levels    <- c(0.50, 0.90, 0.95)
x_max_year       <- NA            # e.g. 5000 to cut the x axis; NA = full length
log_x            <- FALSE         # TRUE: log axis for years after 2099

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

# ------------------------------------------------------------
# 2. Read the per-model spin-outs
# ------------------------------------------------------------
runs <- bind_rows(lapply(ssps, function(s) tibble(ssp = s, model = models_per_ssp[[s]]))) %>%
  mutate(ok = file.exists(spin_file(ssp, model)))

if (any(!runs$ok)) { cat("Missing spin-outs:\n"); print(runs %>% filter(!ok) %>% select(ssp, model)) }
if (require_complete) {
  incomplete <- unique(runs$ssp[!runs$ok])
  if (length(incomplete) > 0) cat("Skipping incomplete SSPs:", ssp_labels[incomplete], "\n")
  runs <- runs %>% filter(!ssp %in% incomplete)
}
runs <- runs %>% filter(ok)
if (nrow(runs) == 0) stop("No spin-out files found under ", base_dir)

spin <- bind_rows(lapply(seq_len(nrow(runs)), function(i) {
  read_csv(spin_file(runs$ssp[i], runs$model[i]), show_col_types = FALSE) %>%
    transmute(SSP = ssp_labels[[runs$ssp[i]]], Model = model_labels[[runs$model[i]]],
              Year, years_after, remaining_Pg = remaining_net_Pg)
}))

# common length per SSP: carry each model's last value forward
spin <- spin %>%
  group_by(SSP) %>%
  complete(Model, years_after = 0:max(years_after)) %>%
  group_by(SSP, Model) %>%
  arrange(years_after, .by_group = TRUE) %>%
  fill(remaining_Pg, .direction = "down") %>%
  mutate(Year = first(Year[!is.na(Year)]) + years_after - first(years_after),
         remaining_frac = remaining_Pg / first(remaining_Pg)) %>%
  ungroup()

# ------------------------------------------------------------
# 3. Multi-model mean per SSP
# ------------------------------------------------------------
spin_mean <- spin %>%
  group_by(SSP, Year, years_after) %>%
  summarise(n_models        = n(),
            remaining_Pg_sd = sd_pop(remaining_Pg),
            remaining_pct_sd = 100 * sd_pop(remaining_frac),
            remaining_Pg_min  = min(remaining_Pg),  remaining_Pg_max  = max(remaining_Pg),
            remaining_pct_min = 100 * min(remaining_frac), remaining_pct_max = 100 * max(remaining_frac),
            remaining_Pg    = mean(remaining_Pg),
            .groups = "drop") %>%
  group_by(SSP) %>%
  arrange(years_after, .by_group = TRUE) %>%
  mutate(remaining_pct      = 100 * remaining_Pg / first(remaining_Pg),
         mineralised_Tg_yr  = 1000 * (lag(remaining_Pg) - remaining_Pg),
         cum_mineralised_Pg = first(remaining_Pg) - remaining_Pg) %>%
  ungroup() %>%
  mutate(SSP = factor(SSP, levels = unname(ssp_labels[ssps])))

write_csv(spin_mean, file.path(out_dir, "spinout_mean_per_ssp.csv"))

# ------------------------------------------------------------
# 4. Years until 50/90/95 % of the 2099 pool is mineralised
# ------------------------------------------------------------
time_to <- function(years_after, frac_remaining, level) {
  idx <- which(frac_remaining <= 1 - level)[1]
  if (is.na(idx)) NA_integer_ else as.integer(years_after[idx])
}

times_model <- spin %>%
  group_by(SSP, Model) %>%
  arrange(years_after, .by_group = TRUE) %>%
  reframe(level = report_levels,
          pool_2099_Pg = first(remaining_Pg),
          years_after_2099 = sapply(report_levels, function(l) time_to(years_after, remaining_frac, l)))
write_csv(times_model, file.path(out_dir, "spinout_times_per_model.csv"))

times_curve <- spin_mean %>%
  group_by(SSP) %>%
  arrange(years_after, .by_group = TRUE) %>%
  reframe(level = report_levels,
          years_mean_curve = sapply(report_levels, function(l) time_to(years_after, remaining_pct / 100, l)))

times_mean <- times_model %>%
  group_by(SSP, level) %>%
  summarise(n_models    = n(),
            pool_2099_Pg_sd = sd_pop(pool_2099_Pg),       # SD first: the next line overwrites the column
            pool_text       = fmt_range(pool_2099_Pg, digits = 1, unit = "Pg N"),
            pool_2099_Pg    = mean(pool_2099_Pg),
            years_mean  = mean(years_after_2099),
            years_sd    = sd_pop(years_after_2099),
            years_min   = min(years_after_2099),
            years_max   = max(years_after_2099),
            .groups = "drop") %>%
  left_join(times_curve, by = c("SSP", "level")) %>%
  left_join(times_model %>% group_by(SSP, level) %>%
              summarise(text = fmt_range(years_after_2099, digits = 0, unit = "years"), .groups = "drop"),
            by = c("SSP", "level"))

cat("\nYears after 2099 until a share of the 2099 organic pool is mineralised:\n")
print(times_mean %>% select(SSP, level, pool_text, years_mean_curve, text),
      n = Inf, width = Inf)
write_csv(times_mean, file.path(out_dir, "spinout_times_mean.csv"))

# ------------------------------------------------------------
# 5. Figures: one line per SSP (multi-model mean), min-max range across models as ribbon
# ------------------------------------------------------------
d_plot <- spin_mean
if (!is.na(x_max_year)) d_plot <- d_plot %>% filter(Year <= x_max_year)
if (log_x) d_plot <- d_plot %>% filter(years_after > 0)

x_scale <- if (log_x) {
  scale_x_log10(name = "Years after 2099", expand = c(0, 0))
} else {
  scale_x_continuous(name = "Year", expand = c(0, 0))
}
x_var <- if (log_x) "years_after" else "Year"

spin_plot <- function(y, y_rng, y_lab, hlines = NULL) {      # y_rng = c(min column, max column)
  p <- ggplot(d_plot, aes(x = .data[[x_var]], colour = SSP, fill = SSP))
  if (!is.null(y_rng)) {
    p <- p + geom_ribbon(aes(ymin = .data[[y_rng[1]]], ymax = .data[[y_rng[2]]]),
                         colour = NA, alpha = 0.2)
  }
  if (!is.null(hlines)) {
    p <- p + geom_hline(yintercept = hlines, linetype = "dotted", colour = "grey50", linewidth = 0.3)
  }
  p + geom_line(aes(y = .data[[y]]), linewidth = 0.5) +
    scale_colour_manual(values = ssp_colors, name = NULL) +
    scale_fill_manual(values = ssp_colors, name = NULL) +
    x_scale +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(y = y_lab) +
    theme_paper() +
    theme(legend.position = "bottom")
}

p_pct <- spin_plot("remaining_pct", c("remaining_pct_min", "remaining_pct_max"),
                   expression(N[thaw*","*org] ~ "remaining [% of 2099 pool]"),
                   hlines = 100 * (1 - report_levels))
p_pg  <- spin_plot("remaining_Pg", c("remaining_Pg_min", "remaining_Pg_max"),
                   expression(N[thaw*","*org] ~ "remaining [Pg N]"))
p_flx <- spin_plot("mineralised_Tg_yr", NULL, expression(N[min] ~ "(Tg N yr"^{-1}*")"))

save_paper(p_pct, file.path(extra_dir, "Fig_spinout_remaining_mean"),     width = 8.5, height = 6)
save_paper(p_pg,  file.path(extra_dir, "Fig_spinout_remaining_mean_PgN"), width = 8.5, height = 6)
save_paper(p_flx, file.path(extra_dir, "Fig_spinout_flux_mean"),          width = 8.5, height = 6)
print(p_pct)

cat("\nDone. Tables in", out_dir, "| figures in", extra_dir, "\n")