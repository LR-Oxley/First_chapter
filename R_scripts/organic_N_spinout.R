# ============================================================
# organic_N_spinout.R
#
# How long does the thawed organic N left at the end of 2099, N_thaw,org,
# take to mineralise if permafrost stops thawing?
#
# Assumptions
#   - No new thaw after 2099: no N is added to N_thaw,org, and no
#     further pre-thaw inorganic N (N_thaw,inorg) is released.
#   - The depth-resolved organic pool at the end of 2099 is the start state.
#   - Climate is recycled: the monthly soil temperatures of the last
#     `recycle_n_years` simulated years (default 2080-2099) are repeated
#     indefinitely. The moisture modifier xi_theta is constant in time,
#     as in the main run.
#   - Mineralisation is exactly the main model's monthly rule
#     (N_min = k_base / 12 * xi_env * N_thaw,org, xi_env = xi_T * xi_theta):
#       N_thaw,org(d) <- N_thaw,org(d) * (1 - k_base/12 * xi_T(d) * xi_theta)
#
# Because the rule is first-order, a pool never reaches exactly zero.
# The script reports the years until 50, 90, 95, 99 and 99.9 % of the
# 2099 pool has been mineralised.
#
# Method: one 20-year climate cycle is simulated once,
# month by month, to get the survival factor of each cell and depth after
# each year of the cycle. After n full cycles plus k years, the pool is
#     P(20n + k) = P_2099 * C_k * S^n
# where C_k is the survival after k years of the cycle and S = C_20.
# This gives the same result as running the monthly loop for thousands of
# years, in a fraction of the time.
#
# Run: sourced at the end of 4D_min_extended.R, section 14 (needs its objects:
#      flux_result (incl. N_thaw_org_final), compute_xi_T(), temp_full, temp_month_dates, temp_idx_months,
#      n_depths_full, depth_keep, depth_vals, k_base, xi_theta,
#      Ea_nitrification, Ed_nitrification, t_opt_C, T_ref_C, land_mask,
#      use_temperature_scaling, ssp, run, out_dir).
#      run = CMIP6 model name (Nor, MRI, MIROC6, FGOALS, E3SM); one spin-out
#      per SSP and model, written to <out_dir>/spinout_<ssp>/.
#
# Main output: spinout_remaining_organic_N_<ssp>_<model>.csv (column names
# unchanged; read by analysis_spinout.R and N_mass_balance_models.R)
# ============================================================

library(terra)
library(dplyr)
library(ggplot2)
source("R_scripts/config.R")
cat("====================================================\n")
cat("SPIN-OUT: mineralisation of remaining organic N after", max(simulation_years),
    "| SSP", ssp, "| model", run, "\n")
cat("====================================================\n")

# -----------------------------
# Settings
# -----------------------------
recycle_n_years   <- 20       # recycle the last 20 simulated years of climate
max_spinout_years <- 20000    # hard stop for the time series
stop_fraction     <- 0.001    # stop once 99.9 % of the net pool is mineralised
report_levels     <- c(0.50, 0.90, 0.95)
map_horizons      <- c(2200, 2500, 3000, 5000)   # calendar years for maps

# tables and rasters stay with the model run (read by analysis_spinout.R and
# N_mass_balance_models.R); the check figures go to graphs/additional_graphs/organic_N_spinout
spin_dir <- file.path(out_dir, paste0("spinout_", ssp))
dir.create(spin_dir, recursive = TRUE, showWarnings = FALSE)
spin_fig_dir <- extra_fig_folder("organic_N_spinout")

last_year   <- max(simulation_years)
cycle_years <- (last_year - recycle_n_years + 1):last_year
cat("Recycling climate of", min(cycle_years), "-", max(cycle_years), "\n")

# -----------------------------
# Start state
# -----------------------------
if (is.null(flux_result$N_thaw_org_final)) {
  stop("flux_result has no N_thaw_org_final. ",
       "Add it to the list returned by compute_flux_monthly_depth_pools().")
}

land01 <- terra::ifel(land_mask, 1, NA)

P0 <- terra::mask(flux_result$N_thaw_org_final, land01)   # kg N m-2, n_depths layers
n_d <- nlyr(P0)

area_m2 <- terra::cellSize(P0[[1]], unit = "m")
P0_pg <- terra::global(P0 * area_m2, "sum", na.rm = TRUE)[, 1] / 1e12
cat("Organic pool at end of", last_year, "by depth (Pg N):\n")
print(data.frame(depth_m = depth_vals, Pg = P0_pg))
cat("Total:", sum(P0_pg), "Pg N\n")

# -----------------------------
# 1. Simulate one climate cycle once: cumulative survival per year
# -----------------------------
temp_years_sel <- as.integer(format(temp_month_dates, "%Y"))
r_month <- k_base / 12

surv_cum <- P0 * 0 + 1          # survival so far within the cycle (1 = untouched)
surv_cum <- terra::mask(surv_cum, land01)
n_na_temp <- 0
cum_files <- character(recycle_n_years)

for (k in seq_along(cycle_years)) {
  yr <- cycle_years[k]
  months_j <- which(temp_years_sel == yr)
  if (length(months_j) != 12) {
    stop("Year ", yr, " has ", length(months_j), " temperature months, expected 12.")
  }
  cat("Cycle year", k, "of", recycle_n_years, "(climate of", yr, ")\n")
  
  for (j in months_j) {
    xi_T <- compute_xi_T(
      temp_full = temp_full,
      month_index_selected = j,
      temp_idx_months = temp_idx_months,
      n_depths_full = n_depths_full,
      depth_keep = depth_keep,
      Ea = Ea_nitrification,
      Ed = Ed_nitrification,
      t_opt_C = t_opt_C,
      T_ref_C = T_ref_C,
      land_mask = land01,
      use_temperature_scaling = use_temperature_scaling
    )
    xi_env <- terra::clamp(xi_T * xi_theta, lower = 0, values = TRUE)
    
    # Missing temperature: treated as no mineralisation (survival 1)
    # rather than letting NA wipe out the pool as it would in the main loop.
    n_na_temp <- n_na_temp +
      sum(terra::global(is.na(xi_env) & !is.na(P0), "sum", na.rm = TRUE)[, 1])
    f_month <- terra::ifel(is.na(xi_env), 1, 1 - r_month * xi_env)
    
    surv_cum <- surv_cum * f_month
  }
  
  cum_files[k] <- file.path(spin_dir, sprintf("surv_cum_cycleyear_%02d_%s.tif", k, run))
  surv_cum <- terra::writeRaster(surv_cum, cum_files[k], overwrite = TRUE,
                                 datatype = "FLT8S")
  gc()
}

if (n_na_temp > 0) {
  cat("Note:", n_na_temp, "cell-depth-months had NA temperature over pooled cells;",
      "treated as no mineralisation.\n")
}

S_cycle <- rast(cum_files[recycle_n_years])     # survival over one full 20-yr cycle
names(S_cycle) <- paste0("depth_", seq_len(n_d))
writeRaster(S_cycle, file.path(spin_dir, paste0("survival_per_", recycle_n_years,
                                                "yr_cycle_", ssp, "_", run, ".nc")),
            overwrite = TRUE, filetype = "NetCDF")

# -----------------------------
# 2. Move to matrices (only cells/depths that carry N)
# -----------------------------
P0_m   <- terra::values(P0)
area_v <- terra::values(area_m2)[, 1]
w0     <- P0_m * area_v                         # kg N per cell and depth
keep   <- which(!is.na(w0) & w0 != 0)
w0v    <- w0[keep]
Sv     <- terra::values(S_cycle)[keep]
Sv[is.na(Sv)] <- 1
depth_of <- col(w0)[keep]
pos     <- w0v > 0

tot0     <- sum(w0v)
tot0_pos <- sum(w0v[pos])
cat("Net pool:", tot0 / 1e12, "Pg N; positive cells only:", tot0_pos / 1e12, "Pg N\n")

never_mask <- Sv >= 1 - 1e-12
cat("Share of the net pool that never mineralises",
    "(always frozen in the recycled climate):",
    round(100 * sum(w0v[never_mask]) / tot0, 2), "%\n")

# -----------------------------
# 3. Annual time series of the remaining pool
# -----------------------------
n_cycles <- ceiling(max_spinout_years / recycle_n_years)

# Find how many cycles are needed (check at cycle boundaries)
v <- w0v; needed <- n_cycles
for (n in seq_len(n_cycles)) {
  v <- v * Sv
  if (abs(sum(v)) / abs(tot0) < stop_fraction) { needed <- n; break }
}
n_cycles <- needed
n_years_out <- n_cycles * recycle_n_years
cat("Running spin-out for", n_years_out, "years\n")

remaining_net <- numeric(n_years_out)
remaining_pos <- numeric(n_years_out)
remaining_by_depth_boundary <- matrix(NA_real_, n_cycles + 1, n_d)
remaining_by_depth_boundary[1, ] <- sapply(1:n_d, function(d) sum(w0v[depth_of == d]))

for (k in seq_len(recycle_n_years)) {
  Ck <- terra::values(rast(cum_files[k]))[keep]
  Ck[is.na(Ck)] <- 1
  v <- w0v * Ck
  for (n in 0:(n_cycles - 1)) {
    t <- n * recycle_n_years + k
    remaining_net[t] <- sum(v)
    remaining_pos[t] <- sum(v[pos])
    if (k == recycle_n_years) {
      remaining_by_depth_boundary[n + 2, ] <- sapply(1:n_d, function(d) sum(v[depth_of == d]))
    }
    v <- v * Sv
  }
  rm(Ck); gc()
}

spin_df <- data.frame(
  Year = last_year + 0:n_years_out,
  years_after = 0:n_years_out,
  remaining_net_Pg = c(tot0, remaining_net) / 1e12,
  remaining_pos_Pg = c(tot0_pos, remaining_pos) / 1e12
) %>%
  mutate(
    remaining_frac_net   = remaining_net_Pg / first(remaining_net_Pg),
    remaining_frac_pos   = remaining_pos_Pg / first(remaining_pos_Pg),
    mineralised_Pg_yr    = lag(remaining_net_Pg) - remaining_net_Pg,
    cumulative_mineralised_Pg = first(remaining_net_Pg) - remaining_net_Pg
  )

write.csv(spin_df, file.path(spin_dir, paste0("spinout_remaining_organic_N_", ssp, "_", run, ".csv")),
          row.names = FALSE)

# -----------------------------
# 4. Headline numbers
# -----------------------------
time_to <- function(frac_remaining, level) {
  idx <- which(frac_remaining <= 1 - level)[1]
  if (is.na(idx)) NA_integer_ else spin_df$years_after[idx]
}

summary_df <- data.frame(
  fraction_mineralised = report_levels,
  years_after_2099_net = sapply(report_levels, function(l) time_to(spin_df$remaining_frac_net, l)),
  years_after_2099_pos = sapply(report_levels, function(l) time_to(spin_df$remaining_frac_pos, l))
) %>%
  mutate(calendar_year_net = last_year + years_after_2099_net)

# Average effective first-order rate in the first cycle
k_eff_first_cycle <- -log(spin_df$remaining_frac_net[recycle_n_years + 1]) / recycle_n_years

cat("\n---------------- SPIN-OUT SUMMARY (SSP", ssp, "model", run, ") ----------------\n")
print(summary_df)
cat("Effective decay rate, first cycle:", signif(k_eff_first_cycle, 3), "yr-1",
    "(e-folding time", round(1 / k_eff_first_cycle), "yr)\n")
cat("(NA = not reached within", n_years_out, "years)\n")

write.csv(summary_df, file.path(spin_dir, paste0("spinout_summary_", ssp, "_", run, ".csv")),
          row.names = FALSE)

# Per-depth rates: why the pool is slow (which depths hold it, how fast they decay)
depth_df <- data.frame(
  depth_index = 1:n_d,
  depth_mid_m = depth_vals,
  pool_2099_Pg = remaining_by_depth_boundary[1, ] / 1e12,
  share_of_pool = remaining_by_depth_boundary[1, ] / sum(remaining_by_depth_boundary[1, ]),
  pool_weighted_cycle_survival = sapply(1:n_d, function(d) {
    i <- depth_of == d & pos
    if (!any(i)) NA else sum(w0v[i] * Sv[i]) / sum(w0v[i])
  })
) %>%
  mutate(
    k_eff_yr     = -log(pool_weighted_cycle_survival) / recycle_n_years,
    half_life_yr = log(2) / k_eff_yr
  )
cat("\nBy depth:\n"); print(depth_df)
write.csv(depth_df, file.path(spin_dir, paste0("spinout_by_depth_", ssp, "_", run, ".csv")),
          row.names = FALSE)

# -----------------------------
# 5. Plots
# -----------------------------
p_rem <- ggplot(spin_df, aes(Year, 100 * remaining_frac_net)) +
  geom_line(linewidth = 1, colour = "#558B3E") +
  geom_hline(yintercept = 100 * (1 - report_levels), linetype = "dotted", colour = "grey50") +
  theme_bw() +
  labs(x = "Year", y = expression(N[thaw*","*org] ~ "remaining [% of 2099 pool]"))
ggsave(file.path(spin_fig_dir, paste0("spinout_remaining_", ssp, "_", run, ".pdf")),
       p_rem, width = 8.5, height = 6, dpi = 300)
print(p_rem)

p_flux <- ggplot(filter(spin_df, years_after > 0), aes(Year, 1000 * mineralised_Pg_yr)) +
  geom_line(colour = "#558B3E") +
  theme_bw() +
  labs(title = paste0("SSP", ssp, ", ", run, ": mineralisation of the remaining organic N"),
       x = "Year", y = expression(N[min] ~ "(Tg N yr"^{-1}*")"))
ggsave(file.path(spin_fig_dir, paste0("spinout_flux_", ssp, "_", run, ".png")),
       p_flux, width = 8.5, height = 6, dpi = 300)
print(p_flux)

# -----------------------------
# 6. Maps: share of each cell's 2099 pool remaining at given years
# -----------------------------
P0_pos  <- terra::ifel(P0 > 0, P0, 0)
P0_cell <- app(P0_pos, sum, na.rm = TRUE)
map_list <- list()
for (yr_h in map_horizons) {
  t <- yr_h - last_year
  if (t < 1 || t > n_years_out) next
  n <- t %/% recycle_n_years; k <- t %% recycle_n_years
  surv_t <- S_cycle^n
  if (k > 0) surv_t <- surv_t * rast(cum_files[k])
  rem <- app(P0_pos * surv_t, sum, na.rm = TRUE) / P0_cell
  rem <- terra::ifel(P0_cell > 0, rem, NA)
  names(rem) <- paste0("remaining_frac_", yr_h)
  map_list[[length(map_list) + 1]] <- rem
}
if (length(map_list) > 0) {
  rem_maps <- rast(map_list)
  writeRaster(rem_maps, file.path(spin_dir, paste0("spinout_remaining_frac_maps_", ssp, "_", run, ".nc")),
              overwrite = TRUE, filetype = "NetCDF")
  if (interactive()) plot(rem_maps, range = c(0, 1))
}

cat("Spin-out outputs written to", spin_dir, "| figures in", spin_fig_dir, "\n")