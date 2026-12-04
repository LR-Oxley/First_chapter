# ==============================================================================
# plot_style.R
#
# Common plotting style for all figures of the paper.
#
# Load it at the top of an analysis script:
#   source("R_scripts/plot_style.R")
#
# Contents
#   1. ssp_colors        colour of each SSP scenario
#   2. theme_paper()     ggplot theme used by all time-series figures
#   3. plot_timeseries() time series: historical period in black, scenarios in colour
#      plot_diag()       the same, with the argument names of the diagnostics scripts
#   4. save_paper()      saves a figure as PDF (and optionally PNG), size in cm
#   5. panel_tags()      panel labels (a), (b), ... starting at any letter
#      latlon_labels()   latitude/longitude labels for polar maps
#
# Used by ALD_models_plot.R, analysis_N_thaw.R, analysis_csv_models.R,
# N_mass_balance_models.R, N_inorg_maps.R, flux_comparison.R and other
# analysis scripts. Keep this file in R_scripts/.
# ==============================================================================

library(ggplot2)
library(dplyr)


# ==============================================================================
# 1. Colours and default figure size
# ==============================================================================

# one colour per scenario; the order here is also the order in all legends
ssp_colors <- c("SSP1-2.6" = "blue",
                "SSP2-4.5" = "orange",
                "SSP3-7.0" = "#D73027",
                "SSP5-8.5" = "#7B3294")

# default size of a single figure (cm) and PNG resolution (dpi)
# (save_paper() has the same values written out as its defaults)
fig_width_cm  <- 8.5
fig_height_cm <- 6
fig_dpi       <- 900


# ==============================================================================
# 2. Theme
#
# Small text, because the figures are saved at their printed size
# (e.g. 8.5 cm wide); all sizes are in points.
# ==============================================================================

theme_paper <- function() {
  theme_minimal(base_size = 5) +
    theme(
      axis.text       = element_text(size = 7),   # tick labels
      axis.title      = element_text(size = 8),   # "Year", y-axis title
      legend.key.size = unit(0.3, "cm"),          # size of each colour patch in the legend
      legend.text     = element_text(size = 5),
      legend.title    = element_text(size = 7),
      plot.tag        = element_text(size = 4),   # panel labels; scripts usually set their own size
      legend.position = "bottom"
    )
}


# ==============================================================================
# 3. Time series
#
# plot_timeseries() draws one line per SSP:
#   - historical years (up to hist_end): drawn once, in black, because all SSPs
#     share the same historical run
#   - scenario years (after hist_end): one colour per SSP
#
# Arguments
#   df        data frame with one row per SSP and year; columns SSP, Year and
#             the columns named in y, y20 and sd
#   y         column with the annual values            -> thin line
#   y20       column with the 20-yr running mean       -> thick line (optional)
#   sd        column with the uncertainty of the running mean
#             -> shaded band y20 +/- sd (optional)
#   ylab      y-axis title (text or expression)
#   show_raw  FALSE = do not draw the thin annual line
#   reverse   TRUE  = values increase downwards (e.g. active-layer depth)
#   zero      TRUE  = dashed horizontal line at 0 (useful for anomalies)
#   hist_end  last historical year; a dashed vertical line marks the year after it
#
# Note: some scripts add ribbons afterwards and then move the last layers to the
# back by their position, so the order of the layers below must stay the same:
# annual lines, running means, uncertainty band, vertical line, zero line.
# ==============================================================================

plot_timeseries <- function(df, y, y20 = NULL, sd = NULL, ylab,
                            show_raw = TRUE, reverse = FALSE, zero = TRUE,
                            hist_end = 2014) {
  
  # SSPs in the order of ssp_colors (legend order)
  df <- df %>% mutate(SSP = factor(SSP, levels = names(ssp_colors)))
  
  # historical part: identical for all SSPs, so keep only one SSP to draw it once
  first_ssp <- levels(droplevels(df$SSP))[1]
  df_hist   <- df %>% filter(Year <= hist_end, SSP == first_ssp)
  df_future <- df %>% filter(Year >  hist_end)
  
  has_running_mean <- !is.null(y20) && y20 %in% names(df)
  has_band         <- has_running_mean && !is.null(sd) && sd %in% names(df) &&
    any(is.finite(df[[sd]]))
  
  p <- ggplot(df, aes(x = Year, group = SSP))
  
  # --- thin lines: annual values ---
  if (show_raw) {
    p <- p +
      geom_line(data = df_hist,   aes(y = .data[[y]]),
                colour = "black", linewidth = 0.15, na.rm = TRUE) +
      geom_line(data = df_future, aes(y = .data[[y]], colour = SSP),
                linewidth = 0.15, na.rm = TRUE)
  }
  
  # --- thick lines: 20-yr running mean ---
  if (has_running_mean) {
    p <- p +
      geom_line(data = df_hist,   aes(y = .data[[y20]]),
                colour = "black", linewidth = 0.4, na.rm = TRUE) +
      geom_line(data = df_future, aes(y = .data[[y20]], colour = SSP),
                linewidth = 0.4, na.rm = TRUE)
  }
  
  # --- shaded band: running mean +/- sd ---
  if (has_band) {
    band <- aes(ymin = .data[[y20]] - .data[[sd]],
                ymax = .data[[y20]] + .data[[sd]])
    p <- p +
      geom_ribbon(data = df_hist, band,
                  fill = "grey22", alpha = 0.2, na.rm = TRUE) +
      geom_ribbon(data = df_future, modifyList(band, aes(fill = SSP)),
                  alpha = 0.2, na.rm = TRUE)
  }
  
  # --- reference lines ---
  p <- p + geom_vline(xintercept = hist_end + 1, linetype = "dashed", colour = "black")
  if (zero)    p <- p + geom_hline(yintercept = 0, linetype = "dashed", colour = "black")
  if (reverse) p <- p + scale_y_reverse()
  
  # --- colours, labels, theme ---
  p +
    scale_colour_manual(values = ssp_colors, drop = FALSE) +
    scale_fill_manual(values = ssp_colors, drop = FALSE) +
    labs(x = "Year", y = ylab, colour = "", fill = "") +
    theme_paper()
}


# plot_diag(): the same plot, with the argument names used in the diagnostics
# scripts (yvar = y, running_var = y20, running_sd_var = sd).
# title, filename and sd_var are accepted for compatibility but not used.
plot_diag <- function(df, yvar, ylab, title = "", filename = NULL,
                      sd_var = NULL, running_var = NULL, running_sd_var = NULL,
                      show_raw = TRUE, reverse = FALSE, zero = TRUE) {
  plot_timeseries(df, y = yvar, y20 = running_var, sd = running_sd_var,
                  ylab = ylab, show_raw = show_raw, reverse = reverse, zero = zero)
}


# ==============================================================================
# 4. Saving figures
#
# save_paper(p, file, width, height, png, dpi)
#   p       the plot
#   file    file name, with or without ".pdf" / ".png"
#   width, height  printed size in cm (default 8.5 x 6)
#   png     TRUE = also save a PNG (at dpi resolution)
#
# The PDF is written with cairo, so special characters such as "–" and "°"
# come out correctly. Returns the file name without extension.
# ==============================================================================

save_paper <- function(p, file, width = 8.5, height = 6, png = FALSE, dpi = 900) {
  file <- sub("\\.(pdf|png)$", "", file)   # remove an extension, if given
  
  ggsave(paste0(file, ".pdf"), p, width = width, height = height,
         units = "cm", device = cairo_pdf)
  
  if (png) {
    ggsave(paste0(file, ".png"), p, width = width, height = height,
           units = "cm", dpi = dpi, bg = "white")
  }
  invisible(file)
}


# ==============================================================================
# 5. Panel labels and map annotation
#    (AGU: panels are labelled (a), (b), ...; maps show latitude and longitude)
# ==============================================================================

# ------------------------------------------------------------------------------
# panel_tags(n, from)
#   Labels "(a)", "(b)", ... for patchwork, starting at any letter.
#   Example: panel_tags(4, from = 2) gives (b), (c), (d), (e).
#   Use as: plot_annotation(tag_levels = panel_tags(4, from = 2))
# ------------------------------------------------------------------------------
panel_tags <- function(n, from = 1) {
  list(paste0("(", letters[from:(from + n - 1)], ")"))
}


# ------------------------------------------------------------------------------
# latlon_labels(crs, ...)
#   Latitude and longitude labels for a polar map, returned as ggplot layers:
#   add them to a map with  + latlon_labels(polar_crs)
#
#   Where the labels go
#     lats         latitude circles to label; the labels sit on the meridian lab_lon
#     lons         meridians to label; the labels sit on the circle lon_lab_lat
#                  (the 180° meridian is not labelled by default, because the
#                   latitude labels are placed on it)
#
#   How they look
#     size         text size (mm, as in geom_text)
#     colour       text colour
#     bold         TRUE = bold text
#     box          TRUE = each label on a semi-transparent white box, so it can
#                  be read on any map colour
#     box_alpha    opacity of the box (0 = invisible, 1 = solid white)
#
#   Maps with several panels (facets)
#     facet_var, facet_value  draw the labels only in the panel where
#                  facet_var == facet_value,
#                  e.g. facet_var = "panel", facet_value = "(a) NorESM2-LM"
#
#   The labels are plotmath expressions such as "60"*degree*"N", so the degree
#   sign works in every session encoding. For the same reason, bold text is made
#   with bold(...) (ggplot's fontface has no effect on such labels), and the
#   numbers are in quotes so that bold() applies to them too.
#   Needs the sf package (loaded by all map scripts).
# ------------------------------------------------------------------------------
latlon_labels <- function(crs, lats = c(60, 70, 80), lons = seq(-120, 120, by = 60),
                          lab_lon = 180, lon_lab_lat = 62.5, size = 1.4, colour = "grey20",
                          bold = FALSE, box = FALSE, box_alpha = 0.7,
                          facet_var = NULL, facet_value = NULL) {
  
  # map coordinates (X, Y) of points given in longitude / latitude
  to_xy <- function(lon, lat) {
    points <- sf::st_as_sf(data.frame(lon = lon, lat = lat),
                           coords = c("lon", "lat"), crs = 4326)
    as.data.frame(sf::st_coordinates(sf::st_transform(points, crs)))
  }
  
  # label text, e.g. "60"*degree*"N", "120"*degree*"E", "60"*degree*"W", "0"*degree
  lat_text <- function(lat) paste0('"', lat, '"*degree*"N"')
  lon_text <- function(lon) {
    ifelse(lon %in% c(0, -180, 180), paste0('"', abs(lon), '"*degree'),
           ifelse(lon > 0,           paste0('"', lon,      '"*degree*"E"'),
                  paste0('"', abs(lon), '"*degree*"W"')))
  }
  
  # one table per label type: position and text
  lat_df <- cbind(to_xy(rep(lab_lon, length(lats)), lats),      label = lat_text(lats))
  lon_df <- cbind(to_xy(lons, rep(lon_lab_lat, length(lons))), label = lon_text(lons))
  
  # only in one panel of a facetted map
  if (!is.null(facet_var)) {
    lat_df[[facet_var]] <- facet_value
    lon_df[[facet_var]] <- facet_value
  }
  
  # bold text
  if (bold) {
    lat_df$label <- paste0("bold(", lat_df$label, ")")
    lon_df$label <- paste0("bold(", lon_df$label, ")")
  }
  
  # labels on a white box (geom_label, no border, slightly rounded corners)
  if (box) {
    boxed <- function(d, ...) {
      geom_label(data = d, aes(x = X, y = Y, label = label), inherit.aes = FALSE,
                 parse = TRUE, size = size, colour = colour,
                 fill = grDevices::adjustcolor("white", alpha.f = box_alpha),
                 label.size = 0, label.padding = unit(0.06, "lines"),
                 label.r = unit(0.05, "lines"), ...)
    }
    return(list(boxed(lat_df, vjust = -0.15),   # latitude labels slightly above their circle
                boxed(lon_df)))
  }
  
  # plain labels
  plain <- function(d, ...) {
    geom_text(data = d, aes(x = X, y = Y, label = label), inherit.aes = FALSE,
              parse = TRUE, size = size, colour = colour, ...)
  }
  list(plain(lat_df, vjust = -0.3),             # latitude labels slightly above their circle
       plain(lon_df))
}