# ==============================================================================
# spinout_times.R
#
# Years until 50 / 90 / 95 % of the SSP1-2.6 organic N pool (end of 2099) is
# mineralised in the spin-out runs, per model and as mean [min, max] across
# the models (numbers for Section 3.4).
#
# Run from the project folder (the folder that contains R_scripts/):
#   Rscript R_scripts/spinout_times.R
#
# Reads: <ext_runs_dir>/<model>_2perc_baseline/spinout_126/
#        spinout_remaining_organic_N_126_<model>.csv   (organic_N_spinout.R)
# ==============================================================================

source("R_scripts/config.R")
models <- c("Nor", "MRI", "MIROC6", "FGOALS")      # SSP1-2.6 models
spin_file <- function(m) file.path(ext_runs_dir, paste0(m, "_2perc_baseline"), "spinout_126",
                                   paste0("spinout_remaining_organic_N_126_", m, ".csv"))
cat("Spin-out folder:", ext_runs_dir, "\n")

# years until a given share of the 2099 pool is mineralised (NA = not reached)
years_to <- function(years, frac, share) years[which(frac <= 1 - share)[1]]

# share of the 2099 pool mineralised after t_end years; a run that stopped
# earlier (99.9 % mineralised) keeps its last value, as in the figure
t_end <- 20000
mineralised_by <- function(years, frac, t) 100 * (1 - frac[max(which(years <= t))])

res <- do.call(rbind, lapply(models, function(m) {
  d    <- read.csv(spin_file(m))
  d    <- d[order(d$years_after), ]
  frac <- d$remaining_net_Pg / d$remaining_net_Pg[1]   # remaining share of the 2099 pool
  data.frame(model     = m,
             pool_2099 = d$remaining_net_Pg[1],
             t50 = years_to(d$years_after, frac, 0.50),
             t90 = years_to(d$years_after, frac, 0.90),
             t95 = years_to(d$years_after, frac, 0.95),
             run_years       = max(d$years_after),                       # length of the spin-out
             mineralised_end = mineralised_by(d$years_after, frac, t_end)) # % of the 2099 pool
}))
print(res)

# mean [min, max] across the models, as in the text
# (models that never reach a share are left out of that statistic; n = number of models used)
fmt <- function(x, d = 1) {
  n <- sum(!is.na(x)); x <- x[!is.na(x)]
  if (n == 0) return("not reached")
  sprintf(paste0("%.", d, "f [%.", d, "f, %.", d, "f]  (n = %d)"), mean(x), min(x), max(x), n)
}
cat("\npool 2099 (Pg N):", fmt(res$pool_2099), "  (should be about 14.0 [11.1, 19.6])\n",
    "50 %:", fmt(res$t50, 0), "years\n",
    "90 %:", fmt(res$t90, 0), "years\n",
    "95 %:", fmt(res$t95, 0), "years\n",
    "mineralised after", t_end, "years:", fmt(res$mineralised_end, 1), "% of the 2099 pool\n")