# ============================================================
# 4D_min_fixT_analysis.R
#
# Separates the increase in mineralisation N_min into
#   (1) the effect of soil warming on the rate, xi_T   ("temperature effect")
#   (2) the effect of active-layer deepening, i.e. a larger organic pool
#       N_thaw,org and longer thaw seasons              ("ALD effect")
#
# Two mineralisation runs per CMIP6 model and SSP, with identical thaw input:
#   transient : xi_T from transient soil temperature (4D_min_models.R)
#               <dir_transient>/<model>_2perc_baseline/
#   fixT      : xi_T from the 1850-1900 monthly climatology per depth
#               (floored at 0 degC); thaw input and gating transient (4D_min_fixT.R)
#               <dir_fixT>/<model>_2perc_fixT/
#
#   M = N_min (or N_inorg, see flux_var), Tg N yr-1
#   dM_transient = M(period) - M(reference)        in the transient run
#   dM_fixT      = M(period) - M(reference)        in the fixT run
#   temperature effect = dM_transient - dM_fixT
#   ALD effect         = dM_fixT
#   temperature share  = temperature effect / dM_transient
#
# Changes are relative to the present day (1995-2014) for the future,
# and relative to 1850-1900 for the historical period.
#
# Uncertainty: every quantity (changes, effects, shares) is computed per
# model first; reported as multi-model mean [min, max] across models
# (SD kept in the csv files). Only models with BOTH runs are used.
#
# Outputs (tables in analysis/4D_min_fixT_analysis, figures in graphs/):
#   temp_attribution_annual.csv            annual N_min, N_inorg, N_thaw,inorg, N_thaw,org, k_eff
#                                          per model and mode
#   temp_attribution_checks.csv            identical-input checks per model
#   temp_attribution_periods_per_model.csv period changes, effects, shares per model
#   temp_attribution_periods.csv           multi-model mean [min, max] (and SD)
#   temp_attribution_cumulative*.csv       cumulative 2021-2099 attribution
#   FigS_temp_attribution_anomaly.pdf/.png supplementary figure (graphs/supplementary): annual N_inorg (or N_min)
#                                          relative to 1995-2014, transient vs fixT,
#                                          multi-model mean, panels (a)-(d) = SSPs
#   with make_extra_figures = TRUE also (graphs/additional_graphs/4D_min_fixT_analysis):
#     Fig_temp_attribution_timeseries_20yr.pdf  the same as 20-yr running means
#     Fig_temp_attribution_share.pdf            temperature share over time
#
# Run after 4D_min_models.R and 4D_min_fixT.R (same SSPs and models).
# The transient and fixT runs must use the same thaw input: the check in
# section 3 (max_diff_N_thaw_inorg_Tg ~ 0) shows whether they do.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(zoo)
})
source("R_scripts/config.R")
source("R_scripts/plot_style.R")      # ssp_colors, theme_paper(), save_paper()


# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------
dir_transient <- main_runs_dir    # 4D_min_models.R runs:  <model>_2perc_baseline
dir_fixT      <- fixT_runs_dir    # 4D_min_fixT.R runs:    <model>_2perc_fixT
out_dir       <- analysis_folder("4D_min_fixT_analysis")   # tables: analysis/4D_min_fixT_analysis
extra_dir     <- extra_fig_folder("4D_min_fixT_analysis")  # additional figures (supplementary figure: fig_supp_dir)

run_folder <- function(model, mode) {
  if (mode == "transient") file.path(dir_transient, paste0(model, "_2perc_baseline"))
  else                     file.path(dir_fixT,      paste0(model, "_2perc_fixT"))
}
diag_fmt <- "arctic_monthly_diagnostics_w_temp%s_1850_2100.csv"

# CSVs from earlier runs use the old column names; renamed on reading
legacy_cols <- c(mineralised_pg_monthly    = "N_min_pg_monthly",
                 total_inorg_pg_monthly    = "N_inorg_pg_monthly",
                 pre_thaw_inorg_available  = "N_thaw_inorg_pg_monthly",
                 pre_thaw_inorg            = "N_thaw_inorg_pg_monthly",
                 organic_pool_remaining_pg = "N_thaw_org_pg",
                 k_T_pool_weighted_mean    = "xi_T_pool_weighted_mean")

ssps       <- c("126", "245", "370", "585")
ssp_labels <- c("126" = "SSP1-2.6", "245" = "SSP2-4.5", "370" = "SSP3-7.0", "585" = "SSP5-8.5")
ssp_colours <- ssp_colors[unname(ssp_labels)]          # from plot_style.R

models_per_ssp <- list(
  "126" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "245" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "370" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM"),
  "585" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM")
)
model_labels <- c(Nor = "NorESM2-LM", MRI = "MRI-ESM2-0", MIROC6 = "MIROC6",
                  FGOALS = "FGOALS-f3-L", E3SM = "E3SM-1-0")
modes <- c("transient", "fixT")

# TRUE: only report SSPs for which every model has both runs
require_complete <- TRUE

preind   <- c(1850, 1900)
present  <- c(1995, 2014)   # present day: last 20 years of the historical run
future   <- c(2080, 2099)
cum_from <- 2021                              # cumulative attribution 2021-2099
smooth_k <- 20

# which flux to attribute: "N_min" (xi_T acts only on this) or "N_inorg"
flux_var <- "N_min"

# figures (AGU: one file per figure, saved at the printed size; text >= 5 pt)
fig_size_cm        <- c(width = 16.5, height = 11)   # 2 x 2 panels, full text width
paper_pt           <- c(axis_title = 7, axis_text = 6, legend = 6, strip = 6)
make_extra_figures <- FALSE      # TRUE: also the 20-yr running-mean version and the share figure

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
pmean <- function(x, yr, p) mean(x[yr >= p[1] & yr <= p[2]], na.rm = TRUE)


# ------------------------------------------------------------
# 2. Read diagnostics: annual totals per SSP, model and mode (Tg N)
# ------------------------------------------------------------
read_one <- function(ssp, model, mode) {
  f <- file.path(run_folder(model, mode), sprintf(diag_fmt, ssp))
  if (!file.exists(f)) return(NULL)
  d <- read_csv(f, show_col_types = FALSE)
  for (old in intersect(names(legacy_cols), names(d))) {   # old column names -> Methods notation
    if (!legacy_cols[[old]] %in% names(d)) names(d)[names(d) == old] <- legacy_cols[[old]]
  }
  d %>%
    group_by(Year) %>%
    summarise(N_min    = 1000 * sum(N_min_pg_monthly,   na.rm = TRUE),
              N_inorg    = 1000 * sum(N_inorg_pg_monthly,   na.rm = TRUE),
              N_thaw_inorg = 1000 * sum(N_thaw_inorg_pg_monthly, na.rm = TRUE),
              N_thaw_org_end       = 1000 * first(N_thaw_org_pg),   # end-of-year pool, Tg N
              xi_T_pool       = mean(xi_T_pool_weighted_mean, na.rm = TRUE),
              .groups = "drop") %>%
    filter(Year <= 2099) %>%
    mutate(SSP = ssp_labels[[ssp]], Model = model_labels[[model]], mode = mode)
}

annual <- bind_rows(lapply(ssps, function(s)
  bind_rows(lapply(models_per_ssp[[s]], function(m)
    bind_rows(lapply(modes, function(md) read_one(s, m, md)))))))

if (nrow(annual) == 0) stop("No diagnostics files found")

# keep only models that have BOTH runs
avail <- annual %>% distinct(SSP, Model, mode) %>%
  count(SSP, Model, name = "n_modes")
both  <- avail %>% filter(n_modes == 2)

status <- avail %>%
  group_by(SSP) %>%
  summarise(n_both = sum(n_modes == 2), .groups = "drop") %>%
  mutate(n_expected = sapply(models_per_ssp, length)[match(SSP, ssp_labels)])
cat("Models with both transient and fixT runs:\n"); print(status)

annual <- annual %>% semi_join(both, by = c("SSP", "Model"))

if (require_complete) {
  keep_ssp <- status$SSP[status$n_both == status$n_expected]
  if (length(keep_ssp) == 0) stop("No SSP has both runs for all models yet.")
  if (length(keep_ssp) < nrow(status)) cat("Using only complete SSPs:", keep_ssp, "\n")
  annual <- annual %>% filter(SSP %in% keep_ssp)
}

annual <- annual %>%
  arrange(SSP, Model, mode, Year) %>%
  group_by(SSP, Model, mode) %>%
  mutate(flux      = .data[[flux_var]],
         pool_mean = (lag(N_thaw_org_end, default = first(N_thaw_org_end)) + N_thaw_org_end) / 2,  # mean pool during the year
         k_eff     = ifelse(pool_mean > 0, N_min / pool_mean, NA_real_)) %>%  # yr-1
  ungroup()

write_csv(annual, file.path(out_dir, "temp_attribution_annual.csv"))


# ------------------------------------------------------------
# 3. Checks: thaw input must be identical in both modes (per model)
# ------------------------------------------------------------
checks <- annual %>%
  select(SSP, Model, mode, Year, N_thaw_inorg, N_thaw_org_end, N_min) %>%
  pivot_wider(names_from = mode, values_from = c(N_thaw_inorg, N_thaw_org_end, N_min)) %>%
  group_by(SSP, Model) %>%
  summarise(
    max_diff_N_thaw_inorg_Tg = max(abs(N_thaw_inorg_transient - N_thaw_inorg_fixT)),  # ~0
    N_thaw_org_2099_transient_Pg     = N_thaw_org_end_transient[Year == 2099] / 1000,
    N_thaw_org_2099_fixT_Pg          = N_thaw_org_end_fixT[Year == 2099] / 1000,          # larger: less mineralised
    N_min_1850_1900_Tg           = mean(N_min_transient[Year <= 1900]),
    N_min_1850_1900_fixT_Tg      = mean(N_min_fixT[Year <= 1900]),        # close, not identical (0 degC floor)
    .groups = "drop")

cat("\nChecks (N_thaw,inorg must be identical in both modes):\n")
print(checks, width = Inf, n = Inf)
write_csv(checks, file.path(out_dir, "temp_attribution_checks.csv"))


# ------------------------------------------------------------
# 4. Period changes and attribution: per model, then mean [min, max]
# ------------------------------------------------------------
per_model <- annual %>%
  group_by(SSP, Model, mode) %>%
  summarise(M_preind  = pmean(flux, Year, preind),
            M_present = pmean(flux, Year, present),
            M_future  = pmean(flux, Year, future),
            .groups = "drop") %>%
  mutate(hist = M_present - M_preind,          # 1850-1900 -> 1995-2014
         fut  = M_future  - M_present) %>%     # 1995-2014 -> 2080-2099
  select(SSP, Model, mode, hist, fut) %>%
  pivot_longer(c(hist, fut), names_to = "change", values_to = "dM") %>%
  pivot_wider(names_from = mode, values_from = dM, names_prefix = "dM_") %>%
  mutate(T_effect   = dM_transient - dM_fixT,
         ALD_effect = dM_fixT,
         T_share    = 100 * T_effect / dM_transient,
         change     = recode(change, hist = "1850-1900 to 1995-2014", fut = "1995-2014 to 2080-2099"))

write_csv(per_model, file.path(out_dir, "temp_attribution_periods_per_model.csv"))

periods_long <- per_model %>%
  pivot_longer(c(dM_transient, dM_fixT, T_effect, ALD_effect, T_share),
               names_to = "quantity", values_to = "value")
# historical change (1850-1900 to 1995-2014): one value for all SSPs
# (each model averaged over its SSP runs, then mean [min, max] across models)
periods_long <- bind_rows(
  periods_long %>% filter(change != "1850-1900 to 1995-2014"),
  periods_long %>% filter(change == "1850-1900 to 1995-2014") %>%
    group_by(Model, change, quantity) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    mutate(SSP = "All SSPs (historical)")
)
periods <- periods_long %>%
  group_by(SSP, change, quantity) %>%
  summarise(n_models = n(), mean = mean(value), min = min(value), max = max(value),
            sd = sd_models(value),
            txt = fmt_range(value, digits = if (first(quantity) == "T_share") 0 else 2),
            .groups = "drop")

cat("\n=== Attribution of the change in", flux_var, "(Tg N yr-1; share in %), mean [min, max] across models ===\n")
print(periods %>%
        select(SSP, change, quantity, txt) %>%
        pivot_wider(names_from = quantity, values_from = txt) %>%
        select(SSP, change, dM_transient, dM_fixT, T_effect, ALD_effect, T_share),
      width = Inf)

write_csv(periods, file.path(out_dir, "temp_attribution_periods.csv"))


# ------------------------------------------------------------
# 5. Cumulative attribution, cum_from-2099 (Pg N): per model, then mean [min, max]
# ------------------------------------------------------------
cum_model <- annual %>%
  group_by(SSP, Model, mode) %>%
  summarise(cum  = sum(flux[Year >= cum_from]) / 1000,
            base = pmean(flux, Year, present),
            .groups = "drop") %>%
  mutate(cum_above_present = cum - base * (2099 - cum_from + 1) / 1000) %>%   # release above present-day level
  select(SSP, Model, mode, cum, cum_above_present) %>%
  pivot_wider(names_from = mode, values_from = c(cum, cum_above_present)) %>%
  mutate(T_effect_cum = cum_above_present_transient - cum_above_present_fixT,
         T_share_cum  = 100 * T_effect_cum / cum_above_present_transient)

write_csv(cum_model, file.path(out_dir, "temp_attribution_cumulative_per_model.csv"))

cumulative <- cum_model %>%
  pivot_longer(c(cum_transient, cum_fixT, T_effect_cum, T_share_cum),
               names_to = "quantity", values_to = "value") %>%
  group_by(SSP, quantity) %>%
  summarise(n_models = n(), mean = mean(value), min = min(value), max = max(value),
            sd = sd_models(value),
            txt = fmt_range(value, digits = if (first(quantity) == "T_share_cum") 0 else 2),
            .groups = "drop")

cat("\n=== Cumulative", flux_var, cum_from, "-2099 (Pg N; share in %), mean [min, max] across models ===\n")
print(cumulative %>% select(SSP, quantity, n_models, txt) %>%
        pivot_wider(names_from = quantity, values_from = txt), width = Inf)
write_csv(cumulative, file.path(out_dir, "temp_attribution_cumulative.csv"))


# ------------------------------------------------------------
# 6. Figures: multi-model mean
#    per model: anomaly relative to 1995-2014 (+ 20-yr running mean);
#    then mean across models
# ------------------------------------------------------------
roll <- function(x) rollmean(x, smooth_k, fill = NA, align = "center")

ts <- annual %>%
  select(SSP, Model, mode, Year, flux) %>%
  pivot_wider(names_from = mode, values_from = flux) %>%
  group_by(SSP, Model) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(transient_anom    = transient - mean(transient[Year >= present[1] & Year <= present[2]]),
         fixT_anom         = fixT      - mean(fixT[Year >= present[1] & Year <= present[2]]),
         transient_anom_20 = roll(transient_anom),
         fixT_anom_20      = roll(fixT_anom)) %>%
  group_by(SSP, Year) %>%
  summarise(across(c(transient_anom, fixT_anom, transient_anom_20, fixT_anom_20), mean),
            .groups = "drop") %>%
  mutate(share_20 = 100 * (transient_anom_20 - fixT_anom_20) / transient_anom_20,   # share of the multi-model mean
         SSP = factor(SSP, levels = unname(ssp_labels)))

# panel titles (a) SSP1-2.6, (b) SSP2-4.5, ... (AGU: lowercase letters)
letter_panels <- function(x) {
  x  <- droplevels(factor(x))
  lv <- levels(x)
  factor(paste0("(", letters[as.integer(x)], ") ", as.character(x)),
         levels = paste0("(", letters[seq_along(lv)], ") ", lv))
}

flux_lab <- if (flux_var == "N_min") expression(N[min] ~ "[Tg N yr"^-1*"]") else
  expression(N[inorg] ~ "[Tg N yr"^-1*"]")
lt_transient <- "Transient soil temperature"
lt_fixT      <- "Soil temperature fixed at 1850\u20131900"

# one panel per SSP: transient (solid) and fixT (dotted), both relative to 1995-2014;
# the shaded gap between them is the temperature effect
plot_pair <- function(d, y_tr, y_fx, lw) {
  d <- d %>% mutate(SSP_panel = letter_panels(SSP))
  ggplot(d, aes(Year)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_ribbon(aes(ymin = .data[[y_fx]], ymax = .data[[y_tr]], fill = SSP), alpha = 0.3) +
    geom_line(aes(y = .data[[y_tr]], colour = SSP, linetype = lt_transient), linewidth = lw) +
    geom_line(aes(y = .data[[y_fx]], colour = SSP, linetype = lt_fixT), linewidth = lw) +
    geom_vline(xintercept = present[2] + 0.5, linetype = "dashed", linewidth = 0.3) +  # start of the scenarios
    facet_wrap(~SSP_panel, ncol = 2) +
    scale_colour_manual(values = ssp_colours, guide = "none") +
    scale_fill_manual(values = ssp_colours, guide = "none") +
    scale_linetype_manual(values = setNames(c("solid", "dotted"), c(lt_transient, lt_fixT)),
                          breaks = c(lt_transient, lt_fixT), name = NULL) +
    scale_x_continuous(limits = c(1850, 2100), breaks = seq(1850, 2100, by = 50),
                       expand = expansion(add = 8)) +            # room so 1850 and 2100 do not touch
    labs(x = "Year", y = flux_lab) +
    theme_paper() +
    theme(axis.text       = element_text(size = paper_pt[["axis_text"]]),
          axis.title      = element_text(size = paper_pt[["axis_title"]]),
          legend.text     = element_text(size = paper_pt[["legend"]]),
          legend.position = "bottom",
          strip.text      = element_text(size = paper_pt[["strip"]], face = "bold"),
          panel.spacing   = unit(0.5, "cm"),
          plot.background = element_rect(fill = "white", colour = NA)) +
    guides(linetype = guide_legend(override.aes = list(colour = "grey20", linewidth = 0.5)))
}

if (nrow(ts) > 0) {
  # ---- supplementary figure: annual values ----
  p_ts_annual <- plot_pair(ts, "transient_anom", "fixT_anom", 0.3)
  print(p_ts_annual)
  save_paper(p_ts_annual, file.path(fig_supp_dir, "FigS_temp_attribution_anomaly"),
             width = fig_size_cm[["width"]], height = fig_size_cm[["height"]], png = TRUE)
  
  if (make_extra_figures) {
    # 20-yr running means
    p_ts <- plot_pair(ts %>% filter(!is.na(transient_anom_20)), "transient_anom_20", "fixT_anom_20", 0.5)
    save_paper(p_ts, file.path(extra_dir, "Fig_temp_attribution_timeseries_20yr"),
               width = fig_size_cm[["width"]], height = fig_size_cm[["height"]])
    
    # temperature share of the increase relative to the present day
    p_share <- ggplot(ts %>% filter(Year >= present[2] + 10, !is.na(share_20)),
                      aes(Year, share_20, colour = SSP)) +
      geom_line(linewidth = 0.6) +
      scale_colour_manual(values = ssp_colours, name = NULL) +
      coord_cartesian(ylim = c(0, 100)) +
      labs(x = "Year", y = "Temperature share of increase [%]") +
      theme_paper() +
      theme(axis.text   = element_text(size = paper_pt[["axis_text"]]),
            axis.title  = element_text(size = paper_pt[["axis_title"]]),
            legend.text = element_text(size = paper_pt[["legend"]]),
            legend.position = "bottom")
    save_paper(p_share, file.path(extra_dir, "Fig_temp_attribution_share"), width = 8.5, height = 7)
  }
}

cat("\nDone. Tables in", out_dir, "| figure in", fig_supp_dir, "\n")