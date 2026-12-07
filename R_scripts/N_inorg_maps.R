# ============================================================
# Maps of the mean annual N_inorg rate (g N m-2 yr-1):
# present day (1995-2014, last 20 years of the historical run) and 2080-2099 per SSP,
# each the mean across the models of that SSP; 2080-2099 optionally relative to
# present day (map_mode). All multi-panel figures are labelled (a), (b), (c), ...
# Figure "Fig5_Ninorg_maps" (section 5, now an additional figure): (a) present day | (b)-(d) anomaly SSP1-2.6, SSP3-7.0, SSP5-8.5,
# with latitude/longitude labels in panel (a); present day in cividis (capped at the 98th percentile),
# changes in inferno. Also saved: the map data (Fig4_map_data.rds) for the combined Figure 4
# and the supplementary figure FigS_Ninorg_pd_SSP245, both drawn by analysis_csv_models.R
#
# Input (mineralisation model, write_yearly_rasters = TRUE), per run:
#   <base_dir>/<model>_2perc_baseline/yearly_nc_<ssp>/
#       arctic_total_inorg_N_monthly_w_temp_sm_<ssp>_<year>.nc   12 months, kg N m-2 month-1
#
# Output: tables, map data (.rds) and GeoTIFFs in analysis/N_inorg_change_maps/,
#         figures in graphs/additional_graphs/N_inorg_change_maps/
#
# Run on the cluster:  sbatch slurm/maps.sh
# ============================================================
library(terra)
library(dplyr)
library(ggplot2)
library(patchwork)
library(sf)
library(rnaturalearth)
source("R_scripts/config.R")
source("R_scripts/plot_style.R")       # theme_paper(), save_paper(), panel_tags(), latlon_labels()


# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------
base_dir <- main_runs_dir
out_dir  <- analysis_folder("N_inorg_change_maps")   # tables and map data: analysis/N_inorg_change_maps
tif_dir  <- file.path(out_dir, "geotiff")             # multi-model maps as GeoTIFF
domain_file <- file.path(thaw_data_dir, "arctic_total_thawed_126_60N_Nor.nc")   # any thaw-script output (land mask)

ssp_labels <- c("126" = "SSP1-2.6", "245" = "SSP2-4.5", "370" = "SSP3-7.0", "585" = "SSP5-8.5")
models_per_ssp <- list(
  "126" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "245" = c("Nor", "MRI", "MIROC6", "FGOALS"),
  "370" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM"),
  "585" = c("Nor", "MRI", "MIROC6", "FGOALS", "E3SM")
)

file_fmt <- "arctic_total_inorg_N_monthly_w_temp_sm_%s_%d.nc"   # %s = SSP, %d = year
pd <- c(1995, 2014)     # present day: last 20 years of the historical run
fu <- c(2080, 2099)

map_mode          <- "difference"   # "absolute", "difference" or "percent"
map_min_present   <- 0.01           # percent mode: mask cells below this present-day rate (g N m-2 yr-1)
map_crs           <- "EPSG:3995"    # polar stereographic

# present-day map: cividis, colour scale capped at this quantile (higher cells: darkest colour)
pd_cap_q <- 0.98
# latitude/longitude labels on the present-day maps
latlon_bold   <- TRUE
latlon_colour <- "grey20"
latlon_box    <- TRUE      # labels on a semi-transparent white box
# map data for the combined Figure 4 (time series + maps), drawn by analysis_csv_models.R
fig4_map_file <- "Fig4_map_data.rds"

n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
terraOptions(tempdir = Sys.getenv("TMPDIR", tempdir()), progress = 0)
dir.create(tif_dir, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# 1. Mean annual rate per run and period (g N m-2 yr-1)
#    all months of the period in one stack: sum / number of years
# ------------------------------------------------------------
template <- crop(rast(domain_file), ext(-179.95, 179.95, 60, 90))
template <- template[[nlyr(template)]]

period_rate <- function(m, s, p) {
  files <- file.path(base_dir, paste0(m, "_2perc_baseline"), paste0("yearly_nc_", s),
                     sprintf(file_fmt, s, p[1]:p[2]))
  files <- files[file.exists(files)]
  if (length(files) == 0) return(NULL)
  r    <- crop(rast(files), template)
  rate <- mask(app(r, "sum", na.rm = TRUE), r[[1]]) / length(files) * 1000   # kg -> g
  if (!compareGeom(rate, template, stopOnError = FALSE)) rate <- resample(rate, template)
  wrap(rate)                                          # wrap() so it survives parallel workers
}

runs <- do.call(rbind, lapply(names(models_per_ssp), function(s)
  data.frame(ssp = s, model = models_per_ssp[[s]])))

results <- parallel::mclapply(seq_len(nrow(runs)), function(i) {
  s <- runs$ssp[i]; m <- runs$model[i]
  list(ssp = s, model = m, present = period_rate(m, s, pd), future = period_rate(m, s, fu))
}, mc.cores = n_cores)

ok <- vapply(results, function(z) !is.null(z$present) && !is.null(z$future), TRUE)
if (any(!ok)) warning("No files for: ", paste(runs$ssp[!ok], runs$model[!ok], collapse = "; "))
results <- lapply(results[ok], function(z) { z$present <- unwrap(z$present); z$future <- unwrap(z$future); z })
cat("Runs used:", length(results), "of", nrow(runs), "\n")


# ------------------------------------------------------------
# 2. Mean, min and max (and population SD) across the models of each SSP
#    2080-2099: per run relative to its own present day, then mean
# ------------------------------------------------------------
mm_mean <- function(lst) mean(rast(lst), na.rm = TRUE)
mm_sd   <- function(lst) stdev(rast(lst), pop = TRUE, na.rm = TRUE)
mm_min  <- function(lst) min(rast(lst), na.rm = TRUE)
mm_max  <- function(lst) max(rast(lst), na.rm = TRUE)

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

change <- function(z) switch(map_mode,
                             absolute   = z$future,
                             difference = z$future - z$present,
                             percent    = { p <- ifel(z$present < map_min_present, NA, z$present); 100 * (z$future - p) / p })

present_mm <- list(); future_mm <- list()
for (s in names(ssp_labels)) {
  runs_s <- Filter(function(z) z$ssp == s, results)
  if (length(runs_s) == 0) next
  pres <- lapply(runs_s, `[[`, "present")
  fut  <- lapply(runs_s, change)
  present_mm[[ssp_labels[[s]]]] <- mm_mean(pres)
  future_mm[[ssp_labels[[s]]]]  <- mm_mean(fut)
  writeRaster(mm_mean(pres), file.path(tif_dir, sprintf("map_Ninorg_present_%s_mean.tif", s)), overwrite = TRUE)
  writeRaster(mm_sd(pres),   file.path(tif_dir, sprintf("map_Ninorg_present_%s_sd.tif", s)),   overwrite = TRUE)
  writeRaster(mm_mean(fut),  file.path(tif_dir, sprintf("map_Ninorg_2080_2099_%s_%s_mean.tif", map_mode, s)), overwrite = TRUE)
  writeRaster(mm_sd(fut),    file.path(tif_dir, sprintf("map_Ninorg_2080_2099_%s_%s_sd.tif", map_mode, s)),   overwrite = TRUE)
  writeRaster(mm_min(pres),  file.path(tif_dir, sprintf("map_Ninorg_present_%s_min.tif", s)),  overwrite = TRUE)
  writeRaster(mm_max(pres),  file.path(tif_dir, sprintf("map_Ninorg_present_%s_max.tif", s)),  overwrite = TRUE)
  writeRaster(mm_min(fut),   file.path(tif_dir, sprintf("map_Ninorg_2080_2099_%s_%s_min.tif", map_mode, s)), overwrite = TRUE)
  writeRaster(mm_max(fut),   file.path(tif_dir, sprintf("map_Ninorg_2080_2099_%s_%s_max.tif", map_mode, s)), overwrite = TRUE)
}

# ------------------------------------------------------------
# 3. Figures: same style as the N_thaw maps
#    (polar stereographic, 25 km grid, compact theme, legend right)
# ------------------------------------------------------------
# all figures of this script are additional (the maps of the paper, Figure 4 and
# FigS_Ninorg_pd_SSP245, are drawn by analysis_csv_models.R from the map data saved below)
fig_dir <- extra_fig_folder("N_inorg_change_maps")
dir.create(file.path(fig_dir, "single"), recursive = TRUE, showWarnings = FALSE)

polar_crs <- "+proj=stere +lat_0=90 +lat_ts=71 +lon_0=0 +datum=WGS84 +units=m"
coast_polar <- st_transform(ne_countries(scale = "medium", returnclass = "sf"), crs = polar_crs)

# 25 km grid: keeps the files small (the 0.1 deg grid gave ~150 MB PDFs)
to_polar_df <- function(r, label) {
  d <- as.data.frame(project(r, polar_crs, res = 25000, method = "bilinear"), xy = TRUE, na.rm = TRUE)
  names(d)[3] <- "value"
  d$panel <- label
  d
}

map_theme <- function() {
  theme_minimal(base_size = 5) +
    theme(plot.background   = element_rect(fill = "white", colour = NA),
          panel.grid        = element_line(color = "grey90", linewidth = 0.1),
          axis.text         = element_blank(),
          axis.ticks        = element_blank(),
          strip.text        = element_text(face = "bold", size = 5, margin = margin(0, 0, 1, 0)),
          panel.spacing     = unit(1, "mm"),
          legend.position   = "right",
          legend.key.width  = unit(0.15, "cm"),
          legend.key.height = unit(0.8, "cm"),
          legend.title      = element_text(size = 5, vjust = 1),
          legend.text       = element_text(size = 4.5),
          legend.margin     = margin(0, 0, 0, 0),
          legend.box.margin = margin(-2, 0, 0, 0),
          plot.margin       = margin(1, 1, 1, 1))
}

# ---- Panel numbering: (a), (b), (c), ... for all multi-panel figures ----
roman <- function(n) letters[n]          # panel letters a, b, c, ... (AGU: no Roman numerals)
roman_panels <- function(x) {                  # prefix panel titles with (a), (b), ... in level order
  x  <- droplevels(factor(x))
  lv <- levels(x)
  factor(paste0("(", roman(as.integer(x)), ") ", as.character(x)),
         levels = paste0("(", roman(seq_along(lv)), ") ", lv))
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

ssp_order <- c("126", "245", "370", "585")
ssp_order <- ssp_order[ssp_labels[ssp_order] %in% names(future_mm)]

# ---- data: present day and 2080-2099 (map_mode) per SSP ----
d_pres <- bind_rows(lapply(ssp_order, function(s) to_polar_df(present_mm[[ssp_labels[[s]]]], ssp_labels[[s]]))) %>%
  mutate(panel = factor(panel, levels = ssp_labels[ssp_order]))
d_fut  <- bind_rows(lapply(ssp_order, function(s) to_polar_df(future_mm[[ssp_labels[[s]]]],  ssp_labels[[s]]))) %>%
  mutate(panel = factor(panel, levels = ssp_labels[ssp_order]))

# keep the plot data, so the figures can be re-drawn locally without rerunning the job
saveRDS(list(d_pres = d_pres, d_fut = d_fut), file.path(out_dir, paste0("map_Ninorg_plotdata_", map_mode, ".rds")))

# ---- colour scales: inferno, no upper limit ----
rate_lab <- expression(N[inorg] ~ "(g N m"^-2 * " yr"^-1 * ")")
chg_lab  <- if (map_mode == "percent") expression(N[inorg] ~ "(%)") else
  expression(N[inorg] ~ "(g N m"^-2 * " yr"^-1 * ")")

pres_scale <- scale_fill_viridis_c(option = "inferno", direction = -1, name = rate_lab,
                                   limits = c(0, NA), oob = scales::squish)

fut_scale <- scale_fill_viridis_c(
  option = "inferno", direction = -1,
  name   = if (map_mode == "absolute") rate_lab else chg_lab,
  limits = c(0, NA), oob = scales::squish)   # negative cells shown as 0, not grey

# ---- save: 2 x 2, columns matching the z* / N_thaw maps, single maps ----
save_set <- function(d, fill_scale, stem) {
  p <- map_plot(d, fill_scale, ncol = 2)                                       # all SSPs
  save_paper(p, file.path(fig_dir, paste0(stem, "_2x2")), width = 8.5, height = 6)
  
  pairs <- list(main = c("126", "585"), supplement = c("245", "370"))          # columns
  for (tag in names(pairs)) {
    panels <- unname(ssp_labels[pairs[[tag]]])
    if (!all(panels %in% levels(d$panel))) next
    p_col <- map_plot(d %>% filter(panel %in% panels) %>%
                        mutate(panel = factor(as.character(panel), levels = panels)),
                      fill_scale, ncol = 1)
    save_paper(p_col, file.path(fig_dir, paste0(stem, "_", tag)), width = 4, height = 6)
  }
  
  for (pn in levels(d$panel)) {                                               # single maps
    p1 <- map_plot(d %>% filter(panel == pn), fill_scale, ncol = 1)
    save_paper(p1, file.path(fig_dir, "single", paste0(stem, "_", gsub("[^A-Za-z0-9]+", "_", pn))),
               width = 8.5, height = 6)
  }
}

save_set(d_pres, pres_scale, "map_Ninorg_present")
save_set(d_fut,  fut_scale,  paste0("map_Ninorg_2080_2099_", map_mode))

# ------------------------------------------------------------
# 4. Present day + 2080-2099 per SSP
#    main: SSP1-2.6 & SSP5-8.5 | supplement: SSP2-4.5 & SSP3-7.0
# ------------------------------------------------------------
pres_lab <- paste0(pd[1], "\u2013", pd[2])
fut_lab  <- "2080\u20132099"

# absolute 2080-2099 N_inorg, whatever map_mode was used in section 2
fut_abs <- function(lab) {
  switch(map_mode,
         absolute   = future_mm[[lab]],
         difference = present_mm[[lab]] + future_mm[[lab]],
         stop("map_mode = 'percent' cannot be converted: rerun with 'absolute' or 'difference'"))
}

pair_df <- function(ssps) {
  bind_rows(lapply(ssps, function(s) {
    lab <- ssp_labels[[s]]
    bind_rows(to_polar_df(present_mm[[lab]], lab) %>% mutate(period = pres_lab),
              to_polar_df(fut_abs(lab),      lab) %>% mutate(period = fut_lab))
  })) %>%
    mutate(panel = factor(paste0(panel, ", ", period),
                          levels = as.vector(t(outer(unname(ssp_labels[ssps]), c(pres_lab, fut_lab),
                                                     paste, sep = ", ")))))
}

# rows = SSP, columns = period (present day | 2080-2099); panels labelled (a)-(d)
pair_plot <- function(d, fill_scale) map_plot(d, fill_scale, ncol = 2)

sets <- list(main = c("126", "585"), supplement = c("245", "370"))
sets <- sets[sapply(sets, function(s) all(ssp_labels[s] %in% names(present_mm)))]
d_pair <- lapply(sets, pair_df)

# one colour scale for all panels (main + supplement), so the figures are comparable
pair_max   <- max(sapply(d_pair, function(d) max(d$value, na.rm = TRUE)))
pair_scale <- scale_fill_viridis_c(option = "inferno", direction = -1, name = rate_lab,
                                   limits = c(0, pair_max), oob = scales::squish)

saveRDS(d_pair, file.path(out_dir, "map_Ninorg_present_future_plotdata.rds"))

for (tag in names(d_pair)) {
  save_paper(pair_plot(d_pair[[tag]], pair_scale),
             file.path(fig_dir, paste0("map_Ninorg_present_future_", tag)),
             width = 8.5, height = 6)
}

# ------------------------------------------------------------
# 5. Main-text figure (2 x 2), same layout as the z* and N_thaw figures:
#   (a)     present-day N_inorg (1995-2014): historical run, the same for all SSPs, so each
#           model is first averaged over its SSP runs, then the mean is taken across the models;
#           with latitude/longitude labels (AGU: maps must show lat/lon)
#   (b)-(d) anomaly 2080-2099 minus 1995-2014 for SSP1-2.6, SSP3-7.0, SSP5-8.5
#   SSP2-4.5 anomaly: single map (single/map_Ninorg_2080_2099_difference_SSP2_4_5)
#   two versions: one shared colour scale, and present day on its own scale (sepscale);
#   each saved large (15 x 12 cm) and small (7.5 x 7.5 cm)
# ------------------------------------------------------------
main_change_ssps <- c("126", "370", "585")

all_models <- unique(unlist(models_per_ssp))
pd_model_maps <- lapply(all_models, function(m) {
  pres <- lapply(Filter(function(z) z$model == m, results), `[[`, "present")
  if (length(pres) == 0) NULL else mean(rast(pres), na.rm = TRUE)
})
pd_all   <- mean(rast(Filter(Negate(is.null), pd_model_maps)), na.rm = TRUE)
d_pd_all <- to_polar_df(pd_all, "pd")

# anomalies per run (future minus own present day), then mean across the models of each SSP
chg_mm <- lapply(main_change_ssps, function(s) {
  runs_s <- Filter(function(z) z$ssp == s, results)
  mm_mean(lapply(runs_s, function(z) z$future - z$present))
})
d_main_chg <- lapply(chg_mm, to_polar_df, label = "chg")

main_max   <- max(c(d_pd_all$value, unlist(lapply(d_main_chg, `[[`, "value"))), na.rm = TRUE)
main_scale <- scale_fill_viridis_c(option = "inferno", direction = -1,
                                   limits = c(0, main_max), oob = scales::squish,
                                   name = expression(N[inorg] ~ "(g N m"^-2 * " yr"^-1 * ")"))
# present day on its own scale: cividis (as the present-day maps of Figures 2 and 3), capped at the
# pd_cap_q quantile (rounded up to 0.1), so a few high cells do not compress the rest of the map
pd_nmax    <- ceiling(quantile(d_pd_all$value, pd_cap_q, na.rm = TRUE) * 10) / 10
cat(sprintf("Present-day N_inorg map: colour scale 0-%.1f g N m-2 yr-1 (%.0fth percentile); %.1f %% of the cells are higher\n",
            pd_nmax, 100 * pd_cap_q, 100 * mean(d_pd_all$value > pd_nmax, na.rm = TRUE)))
pd_scale   <- scale_fill_viridis_c(option = "cividis", direction = -1,
                                   limits = c(0, pd_nmax), oob = scales::squish,
                                   name = rate_lab)
chg_lim    <- c(0, max(unlist(lapply(d_main_chg, `[[`, "value")), na.rm = TRUE))
chg_scale  <- scale_fill_viridis_c(option = "inferno", direction = -1,
                                   limits = chg_lim, oob = scales::squish,
                                   name = expression(N[inorg] ~ "(g N m"^-2 * " yr"^-1 * ")"))

main_versions <- list(
  large = list(size = c(15, 12), strip = 7, tag = 7, leg_title = 7, leg_text = 6,
               legend = "right", key_w = 0.2, key_h = 0.9, latlon_size = 1.8,
               pd_title  = paste0("Present day (", pd[1], "\u2013", pd[2], ")"),
               chg_title = function(s) paste(ssp_labels[[s]], "anomaly")),
  small = list(size = c(7.5, 7.5), strip = 5, tag = 5.5, leg_title = 5, leg_text = 4.5,
               legend = "bottom", key_w = 1.5, key_h = 0.15, latlon_size = 1.2,
               pd_title  = paste0(pd[1], "\u2013", pd[2]),
               chg_title = function(s) ssp_labels[[s]])
)

make_main_maps <- function(v, pd_fill, chg_fill) {
  one_map <- function(d, title, fill_scale) {
    # single panel each; panel labels come from the patchwork tags (a), (b), ...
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
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
    theme(plot.tag         = element_text(size = v$tag, face = "bold"),
          legend.position  = v$legend,
          legend.box       = "vertical",                    # two legends: stacked
          legend.spacing.y = unit(0.5, "mm"))
}

for (nm in names(main_versions)) {
  v <- main_versions[[nm]]
  save_paper(make_main_maps(v, main_scale, main_scale),
             file.path(fig_dir, paste0("map_Ninorg_main_pd_change_", nm)),
             width = v$size[1], height = v$size[2])
  save_paper(make_main_maps(v, pd_scale, chg_scale),
             file.path(fig_dir, paste0("map_Ninorg_main_pd_change_sepscale_", nm)),
             width = v$size[1], height = v$size[2])
}

# Figure 5 as its own file under the paper name (AGU revision: one file per figure)
fig5_version  <- "large"     # "large" (15 x 12 cm) or "small" (7.5 x 7.5 cm)
fig5_sepscale <- TRUE        # TRUE: present day (a) on its own colour scale
v5 <- main_versions[[fig5_version]]
fig5 <- if (fig5_sepscale) make_main_maps(v5, pd_scale, chg_scale) else make_main_maps(v5, main_scale, main_scale)
print(fig5)
save_paper(fig5, file.path(fig_dir, "Fig5_Ninorg_maps"), width = v5$size[1], height = v5$size[2])

# map data for the combined Figure 4 (time series (a)-(b) + these maps (c)-(f)); read
# automatically by analysis_csv_models.R, which therefore runs after this script
map_data <- list(d_pd      = d_pd_all,                                     # present day, g N m-2 yr-1
                 d_chg     = setNames(d_main_chg, unname(ssp_labels[main_change_ssps])),  # changes
                 d_chg_245 = NULL,                                         # SSP2-4.5 change (below)
                 pd_lim    = c(0, pd_nmax), chg_lim = chg_lim,
                 pd_period = pd, fu_period = fu)

# ---- 5b. single maps for the supplement on the colour scale of the main figure (main_scale),
#          8.5 x 6 cm, so they can be compared directly with figure 5 ----
#   Ninorg_present_day_mainscale       present day, all models and SSPs (as panel (a))
#   Ninorg_present_SSP2_4_5_mainscale  present day of the SSP2-4.5 runs
#   Ninorg_change_SSP2_4_5_mainscale   2080-2099 minus 1995-2014, SSP2-4.5
runs_245 <- Filter(function(z) z$ssp == "245", results)
if (length(runs_245) > 0) {
  single_main <- list(
    Ninorg_present_day_mainscale      = list(d = d_pd_all, title = paste0(pd[1], "\u2013", pd[2])),
    Ninorg_present_SSP2_4_5_mainscale = list(d = to_polar_df(mm_mean(lapply(runs_245, `[[`, "present")), "pd245"),
                                             title = paste0(ssp_labels[["245"]], " (", pd[1], "\u2013", pd[2], ")")),
    Ninorg_change_SSP2_4_5_mainscale  = list(d = to_polar_df(mm_mean(lapply(runs_245, function(z) z$future - z$present)), "chg245"),
                                             title = ssp_labels[["245"]])
  )
  for (nm in names(single_main)) {
    sm <- single_main[[nm]]
    p1 <- map_plot(sm$d %>% mutate(panel = sm$title), main_scale, ncol = 1, number = FALSE)
    save_paper(p1, file.path(fig_dir, "single", nm), width = 8.5, height = 6)
  }
  # SSP2-4.5 change for the supplementary figure FigS_Ninorg_pd_SSP245 (drawn by analysis_csv_models.R)
  map_data$d_chg_245 <- single_main$Ninorg_change_SSP2_4_5_mainscale$d
  
  chg245_max <- max(single_main$Ninorg_change_SSP2_4_5_mainscale$d$value, na.rm = TRUE)
  if (chg245_max > main_max) cat("Note: SSP2-4.5 change exceeds the main colour scale (", round(chg245_max, 2),
                                 ">", round(main_max, 2), "g N m-2 yr-1); highest cells are capped\n")
}

# map data for Figure 4 and FigS_Ninorg_pd_SSP245; read by analysis_csv_models.R,
# which therefore runs after this script
saveRDS(map_data, file.path(out_dir, fig4_map_file))
cat("Map data saved to", file.path(out_dir, fig4_map_file), "\n")

w_pd <- cellSize(pd_all, mask = TRUE, unit = "m")
cat("\nPresent-day N_inorg (", pd[1], "-", pd[2], "), all models, pan-Arctic mean: ",
    sprintf("%.3f g N m-2 yr-1", global(pd_all * w_pd, "sum", na.rm = TRUE)[1, 1] / global(w_pd, "sum", na.rm = TRUE)[1, 1]),
    "\n", sep = "")

# pan-Arctic (area-weighted) mean per run, then mean [min, max] across the models of each SSP
area_mean <- function(r) {
  w <- cellSize(r, mask = TRUE, unit = "m")
  global(r * w, "sum", na.rm = TRUE)[1, 1] / global(w, "sum", na.rm = TRUE)[1, 1]
}
run_means <- do.call(rbind, lapply(results, function(z) data.frame(
  SSP = ssp_labels[[z$ssp]], model = z$model,
  present = area_mean(z$present), future = area_mean(z$future),
  change  = area_mean(z$future - z$present))))
map_numbers <- do.call(rbind, lapply(split(run_means, run_means$SSP), function(d) data.frame(
  SSP = d$SSP[1], n_models = nrow(d),
  future_text  = fmt_range(d$future,  digits = 3, unit = "g N m-2 yr-1"),
  change_text  = fmt_range(d$change,  digits = 3, unit = "g N m-2 yr-1"))))
# present day: one value for all SSPs (each model averaged over its SSP runs)
pd_per_model <- tapply(run_means$present, run_means$model, mean)
cat("\nPresent-day N_inorg (", pd[1], "-", pd[2], "), all SSPs, pan-Arctic mean: ",
    fmt_range(pd_per_model, digits = 3, unit = "g N m-2 yr-1"), "\n", sep = "")
cat("\nN_inorg, pan-Arctic mean per model, mean [min, max] across models:\n")
print(map_numbers, row.names = FALSE)
write.csv(run_means,   file.path(out_dir, "Ninorg_map_numbers_per_model.csv"), row.names = FALSE)
write.csv(map_numbers, file.path(out_dir, "Ninorg_map_numbers.csv"),           row.names = FALSE)

cat("Done. Maps in", fig_dir, "| tables and map data in", out_dir, "| GeoTIFFs in", tif_dir, "\n")