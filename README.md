# Nitrogen mobilised by permafrost thaw in the pan-Arctic, 1850–2099

R code for the manuscript "Pan-Arctic Permafrost Thaw Exposes a Large, Slowly Mineralizing Nitrogen Pool".
The code estimates how much previously frozen soil nitrogen (N) enters the active layer of the pan-Arctic (60–90° N) as permafrost thaws, and how much of it becomes inorganic N.
The calculation runs from 1850 to 2099 for five CMIP6 models and four SSP scenarios.

The code only tracks N that was frozen before thaw, i.e. N stored below the pre-industrial (1850–1900) active layer.
It does not cover N cycling in soil that was already part of the active layer before 1850.

## Getting started

Before running the code on your own system:

1. **Download the input data** from Zenodo (https://doi.org/10.5281/zenodo.24969848) into a folder `input_data/` in the project folder. Then move the active-layer files back into one subfolder per scenario, as the scripts expect:
   ```bash
   cd input_data
   for ssp in 126 245 370 585; do
     mkdir -p ALD_$ssp
     for f in ALD_${ssp}_*.nc; do mv "$f" ALD_$ssp/${f#ALD_${ssp}_}; done
   done
   mkdir -p ESA_ALD_files && mv ESA_ALD_present_day.nc ESA_ALD_files/
   ```
2. **Set your paths in `R_scripts/config.R`.** `model_output_dir` points to the storage server used for this study and must be changed to a folder with enough space. All other paths are relative to the project folder and can stay as they are.
3. **Adapt the SLURM job scripts** in `slurm_scripts/` to your cluster: `--chdir` (path to your project folder), `--account`, `--partition`, `--qos`, and the `module load` lines.
4. **Run all scripts from the project folder** (the folder that contains `R_scripts/`), because they load `R_scripts/config.R` with a relative path.

---

## Folders

All scripts are run from the project folder (the folder that contains `R_scripts/`).
All paths are set once in `R_scripts/config.R`.

```
project/
├── R_scripts/                  config.R, plot_style.R, organic_N_spinout.R, spinout_times.R
├── slurm_scripts/              SLURM job scripts for the long runs on a cluster
├── *.R                         model and analysis scripts
├── input_data/                 input datasets (not included, see "Input data")
├── output_data/                z* and N in the active layer (thaw_data_dir)
├── graphs/
│   ├── main_text/              figures of the main text
│   ├── supplementary/          figures of the Supporting Information
│   └── additional_graphs/      all other figures, one subfolder per script
└── analysis/                   tables (csv) of the analysis scripts, one subfolder per script
    ├── ALD_models_plot/
    ├── analysis_N_thaw/
    └── ...
```

The mineralisation runs are large (monthly, depth-resolved NetCDF files), so they are written outside the project, to `model_output_dir`.

| Setting in `config.R` | Default | Content |
|---|---|---|
| `thaw_data_dir` | `output_data` | bias-corrected z\* (`ALD_corr_*.nc`) and N in the active layer (`arctic_total_thawed_*.nc`) |
| `model_output_dir` | storage server path | root folder of the mineralisation runs |
| `main_runs_dir` | `<model_output_dir>/mineralisation_output_data_final_corr` | runs of `4D_min_models.R` |
| `ext_runs_dir` | `<model_output_dir>/mineralisation_output_data_ext_corr` | runs of `4D_min_extended.R`, including the spin-out |
| `fixT_runs_dir` | `<model_output_dir>/mineralisation_output_data_fixT_corr` | runs of `4D_min_fixT.R` |
| `fig_main_dir` | `graphs/main_text` | main-text figures |
| `fig_supp_dir` | `graphs/supplementary` | supplementary figures |
| `fig_extra_root` | `graphs/additional_graphs` | all other figures |
| `analysis_dir` | `analysis` | tables of the analysis scripts |

`config.R` also has two helpers that create the folders when needed:
`analysis_folder("<script>")` gives `analysis/<script>`, and `extra_fig_folder("<script>")` gives `graphs/additional_graphs/<script>`.

Before running the code on another system, change `model_output_dir` (and, if needed, the other paths) in `config.R`.

---

## Workflow

The main scripts run in this order. Each one reads the output of the one before it.

```
ALD_models_plot.R  ->  N_thaw_models.R  ->  4D_min_models.R  ->  analysis scripts
   (z*)                 (N_AL)               (N_thaw, N_min, N_inorg)  (figures, numbers)
```

All plotting scripts take their colours, theme and figure sizes from `R_scripts/plot_style.R`.

### 1. Main model chain

| Script | What it does | Main output |
|---|---|---|
| `ALD_models_plot.R` | Bias-corrects the active-layer depth z\* of each CMIP6 model against ESA Permafrost_cci (2000–2020) and limits it to 0–5 m. Also makes the z\* time series, maps and tables. | `output_data/ALD_corr_<ssp>_60N_<model>.nc`; tables in `analysis/ALD_models_plot/` |
| `N_thaw_models.R` | Scales a land-cover-specific N depth profile to the soil N stock and integrates it from the surface to z\*. The result is the total N in the active layer, N_AL. | `output_data/arctic_total_thawed_<ssp>_60N_<model>.nc` |
| `4D_min_models.R` | Computes the newly thawed N relative to 1850–1900 and splits it into pre-thaw inorganic and organic N. It then mineralises the organic pool every month, by depth layer, using soil temperature and moisture. | `<main_runs_dir>/<model>_2perc_baseline/arctic_monthly_diagnostics_w_temp<ssp>_1850_2100.csv` and yearly/monthly NetCDF maps |

### 2. Analysis and figures

Run these after all runs of the main chain have finished. Tables go to `analysis/<script name>/`, figures to `graphs/` (see "Figures of the paper").

| Script | What it does | Reads |
|---|---|---|
| `N_thaw_check.R` | Checks N_AL for the present day (1995–2014) with the raw and the bias-corrected z\* of each model, with the ESA CCI z\*, and with z\* = 3 m and 5 m.  | z\* files of `ALD_models_plot.R`, input data |
| `analysis_N_thaw.R` | N_AL and N_thaw,cum per model: pan-Arctic and biome stocks, numbers for the text, N stocks 0–3 m and 0–5 m, time series, maps of the present day and of the change by 2080–2099, the biome map and the N depth profiles. | output of `N_thaw_models.R` |
| `N_inorg_change_maps.R` | Maps of N_inorg (g N m⁻² yr⁻¹): present day and change by 2080–2099, multi-model mean per SSP (GeoTIFFs in `analysis/N_inorg_change_maps/geotiff/`). Also saves the map data for Figure 4 and Figure S7 (`analysis/N_inorg_change_maps/Fig4_map_data.rds`). Run it **before** `analysis_csv_models.R`. | monthly NetCDF maps of `4D_min_models.R` |
| `analysis_csv_models.R` | Pan-Arctic time series (relative to 1995–2014), the numbers for the text, mineralisation rates and a bookkeeping check. Draws Figure 4 and Figures S7–S11. | diagnostics CSVs of `4D_min_models.R`, `analysis/N_inorg_change_maps/Fig4_map_data.rds` |
| `N_mass_balance_models.R` | N mass balance (frozen, thawed organic, released as inorganic N) for every model run, with the spin-out after 2099 (Figure 5), and the supplementary table of the N fate in %. | output of `N_thaw_models.R`, `4D_min_models.R`, `4D_min_extended.R` |
| `N_inorg_maps.R` | Map of N_inorg (g N m⁻² yr⁻¹) averaged over a chosen period, as the mean of the models of each SSP, in discrete classes, with map statistics per model. | monthly NetCDF maps of `4D_min_models.R` |
| `flux_comparison.R` | Compares N_inorg from thaw with N fixation and N deposition, pan-Arctic and by biome, for the present day (1995–2014) and 2080–2099 (SSP1-2.6, SSP3-7.0, SSP5-8.5). Present-day fixation and deposition are the mean of CMIP6 and observations. Draws Figure 6 and Figure S13 and writes the supplementary flux tables. Loaded tables are cached in `analysis/flux_comparison/cache/`; `Rscript flux_comparison.R load` only fills the cache. | output of `4D_min_models.R`, CMIP6 fixation and deposition |

### 3. Spin-out after 2099

| Script | What it does | Main output |
|---|---|---|
| `4D_min_extended.R` | Same model as `4D_min_models.R`, written to `ext_runs_dir`. At the end it runs the spin-out with `R_scripts/organic_N_spinout.R`. | same output as `4D_min_models.R`, plus `spinout_<ssp>/` |
| `R_scripts/organic_N_spinout.R` | Spin-out of the organic pool N_thaw,org left in 2099: no further thaw, soil temperatures of 2080–2099 repeated, same monthly mineralisation rule. Runs until 99.9 % of the pool is mineralised. Not run on its own. | `<ext_runs_dir>/<model>_2perc_baseline/spinout_<ssp>/spinout_remaining_organic_N_<ssp>_<model>.csv` and maps; check figures in `graphs/additional_graphs/organic_N_spinout/` |
| `analysis_spinout.R` | Multi-model mean of the spin-out per SSP: remaining N_thaw,org, N_min and the years until 50, 90 and 95 % of the 2099 pool is mineralised. | tables in `analysis/analysis_spinout/` |
| `R_scripts/spinout_times.R` | Numbers for the text (Section 3.4): the 2099 pool, the years until 50, 90 and 95 % of it is mineralised, and the share mineralised after 20 000 years, per model and as mean [min, max]. | tables in `analysis/spinout_times/` |

### 4. Temperature experiment

| Script | What it does | Main output |
|---|---|---|
| `4D_min_fixT.R` | Same as `4D_min_models.R`, but ξ_T is calculated from the 1850–1900 monthly soil-temperature climatology of each layer (at least 0 °C). Thaw stays transient, so only the effect of soil warming on the mineralisation rate is removed. | `<fixT_runs_dir>/<model>_2perc_fixT/` |
| `4D_min_fixT_analysis.R` | Splits the increase in N_min into a temperature effect (transient run − fixT run) and an active-layer effect (change in the fixT run). Draws Figure S12. | tables in `analysis/4D_min_fixT_analysis/` |

### 5. Helpers (in `R_scripts/`)

| Script | What it does |
|---|---|
| `config.R` | All folder paths (see "Folders") and the helpers `analysis_folder()` and `extra_fig_folder()`. |
| `plot_style.R` | Common plotting style: SSP colours, `theme_paper()`, `plot_timeseries()`, `plot_diag()`, `save_paper()` (PDF; PNG at 900 dpi on request), `panel_tags()` and `latlon_labels()`. |

---

## Figures of the paper

Each figure is saved as one file (PDF, most also as PNG), at its printed size.

### Main text (`graphs/main_text/`)

| Figure | File | Script |
|---|---|---|
| 1 | `schematic.pdf` | not made with R (added separately) |
| 2 | `Fig2_zstar.pdf` | `ALD_models_plot.R` |
| 3 | `Fig3_Nthaw.pdf` | `analysis_N_thaw.R` |
| 4 | `Fig4_Ninorg_with_maps_anomaly.pdf` | `analysis_csv_models.R` (maps from `N_inorg_change_maps.R`) |
| 5 | `Fig_N_fate_PgN.pdf` | `N_mass_balance_models.R` |
| 6 | `N_flux_comparison_by_biome_Tg_yr.pdf` | `flux_comparison.R` |

### Supporting Information (`graphs/supplementary/`)

| Figure | File | Script |
|---|---|---|
| S1 | `Fig1_biomes_profiles.pdf` | `analysis_N_thaw.R` |
| S2 | `Fig_ALD_individual_models_by_SSP.pdf` | `ALD_models_plot.R` |
| S3 | `FigS_zstar_pd_SSP245.pdf` | `ALD_models_plot.R` |
| S4 | `map_zstar_bias_by_model.pdf` | `ALD_models_plot.R` |
| S5 | `Fig_thawed_N_models_by_SSP_present.pdf` | `analysis_N_thaw.R` |
| S6 | `FigS_Nthaw_pd_SSP245.pdf` | `analysis_N_thaw.R` |
| S7 | `FigS_Ninorg_pd_SSP245.pdf` | `analysis_csv_models.R` (maps from `N_inorg_change_maps.R`) |
| S8 | `FigS_Ninorg_components_per_m2_anomaly.pdf` | `analysis_csv_models.R` |
| S9 | `FigS_Nthaw_inorg_per_m2_models_by_SSP_anomaly.pdf` | `analysis_csv_models.R` |
| S10 | `FigS_Nthaw_org_anomaly.pdf` | `analysis_csv_models.R` |
| S11 | `FigS_xi_env_anomaly.pdf` | `analysis_csv_models.R` |
| S12 | `FigS_temp_attribution_anomaly.pdf` | `4D_min_fixT_analysis.R` |
| S13 | `N_flux_comparison_by_biome_g_m2_yr.pdf` | `flux_comparison.R` |

All other figures (checks, alternative versions, single maps, slide figures) are saved in `graphs/additional_graphs/<script name>/`.

---

## Usage

### On a cluster (recommended)

The model runs and the slow analysis steps take hours and need a lot of memory, so run them with the SLURM job scripts in `slurm_scripts/`. Submit them from the project folder:

| Job script | Runs |
|---|---|
| `slurm_scripts/run_n_thaw_models.slurm` | `N_thaw_models.R` (N in the active layer) |
| `slurm_scripts/run_4D_min_models.slurm` | `4D_min_models.R` (main mineralisation runs) |
| `slurm_scripts/run_4D_min_ext.slurm` | `4D_min_extended.R` (runs with the spin-out after 2099) |
| `slurm_scripts/run_4D_min_fixT.slurm` | `4D_min_fixT.R` (fixed-temperature runs) |
| `slurm_scripts/run_inorg_maps.slurm` | `N_inorg_change_maps.R` (N_inorg maps and the map data for Figure 4) |
| `slurm_scripts/load_flux_comparison.slurm` | `flux_comparison.R load` (fills the cache of the flux comparison) |

```bash
sbatch slurm_scripts/run_n_thaw_models.slurm
sbatch slurm_scripts/run_4D_min_models.slurm
```

Before submitting, check the header of each job script (account, partition, run time, memory) and adapt it to your cluster. Submit the jobs in the order of the workflow: a job can only start once the output of the step before it exists.

### Single runs

`N_thaw_models.R` and the `4D_min_*` scripts run once per SSP and model. All commands are run from the project folder:

```bash
# all models and SSPs in one run
Rscript ALD_models_plot.R

# main chain: one SSP and one model per call
Rscript N_thaw_models.R 585 Nor
Rscript 4D_min_models.R 585 Nor

# optional experiments, one SSP and model per call
Rscript 4D_min_extended.R 126 Nor      # spin-out after 2099
Rscript 4D_min_fixT.R 585 Nor          # fixed-temperature run

# analysis: after all runs have finished
Rscript N_thaw_check.R 585
Rscript analysis_N_thaw.R
Rscript N_inorg_change_maps.R          # before analysis_csv_models.R (map data)
Rscript analysis_csv_models.R
Rscript N_mass_balance_models.R
Rscript N_inorg_maps.R
Rscript flux_comparison.R
Rscript analysis_spinout.R
Rscript R_scripts/spinout_times.R
Rscript 4D_min_fixT_analysis.R
```

Arguments:

- `ssp`: `126`, `245`, `370`, `585`
- `model`: `Nor` (NorESM2-LM), `MRI` (MRI-ESM2-0), `MIROC6`, `FGOALS` (FGOALS-f3-L), `E3SM` (E3SM-1-0; only SSP3-7.0 and SSP5-8.5)

To run every model and scenario:

```bash
for ssp in 126 245 370 585; do
  for model in Nor MRI MIROC6 FGOALS E3SM; do
    if [ "$model" = "E3SM" ] && { [ "$ssp" = "126" ] || [ "$ssp" = "245" ]; }; then continue; fi
    Rscript N_thaw_models.R $ssp $model
    Rscript 4D_min_models.R $ssp $model
  done
done
```

---

## Input data
The input data are not included in this repository. Their processed versions are available at Zenodo (https://doi.org/10.5281/zenodo.24969848); see "Getting started" for how to set them up.
The scripts expect them in `input_data/`:

| File | Content | Source |
|---|---|---|
| `ALD_<ssp>/<model>_regrid_filled.nc` | Active-layer depth of each CMIP6 model, regridded and gap-filled | CMIP6 |
| `ALD_<ssp>/<model>_regrid.nc` | Same, without gap-filling (used only to evaluate the models) | CMIP6 |
| `ESA_ALD_files/ESA_ALD_present_day.nc` | Observed active-layer depth, 2000–2020 | ESA Permafrost_cci |
| `TN_30deg_corr.nc` | Soil organic N stock, 0–3 m (kg N m⁻²) | Palmtag et al. (2022) |
| `LC_60deg.nc` | Land-cover classes (IGBP) | MODIS |
| `mean_verttemp_ssp<ssp>_60deg.nc` | Monthly soil temperature by depth (K), multimodel mean per SSP | CMIP6 |
| `sm_<ssp>_60deg.nc` | Relative soil moisture | CMIP6 (IPSL-CM6A-LR) |
| `dep_1850_2100_ssp<ssp>_totalN.nc` | N deposition (kg N m⁻² s⁻¹) | CMIP6 forcing |
| `fix_1850_2100_ssp<ssp>.nc` | N fixation (kg N m⁻² s⁻¹) | CMIP6 (NorESM2-MM) |

---

## Model in short

Symbols follow the Methods of the manuscript. The code uses the same names, with an underscore in place of the comma (N_thaw,org → `N_thaw_org`).

1. **N in the active layer.** For each land-cover class *i*:

   N_AL = 1 / (1 − f_inorg) · ∫₀^z\* n_org,conc(i, z) dz

   where n_org,conc(i, z) = a_i + b_i · exp(−k_i z), scaled to the soil N stock between 0 and 3 m. Wetlands have a uniform profile.

2. **Thawed N.**
   - N_thaw,cum(t) = N_AL(t) − mean N_AL over 1850–1900
   - N_thaw(t) = N_thaw,cum(t) − N_thaw,cum(t − 1)

3. **Split.**
   - Pre-thaw inorganic N: N_thaw,inorg = f_inorg · N_thaw (f_inorg = 0.01), released evenly over June–August.
   - The rest goes into an organic pool, N_thaw,org(x, y, d). It is spread over soil layers down to 5 m in proportion to the N profile.

4. **Mineralisation.** Every month, in every layer:

   N_min = k_base / 12 · ξ_env · N_thaw,org, with ξ_env = ξ_T · ξ_θ

   - k_base = 0.02 yr⁻¹
   - ξ_T is a peaked Arrhenius function of soil temperature (E_a = 80 kJ mol⁻¹, E_d = 200 kJ mol⁻¹, T_opt = 28 °C), normalised to 1 at 25 °C and set to 0 in frozen layers.
   - ξ_θ depends on relative soil moisture (optimum 0.65).

5. **Total mobilised inorganic N.** N_inorg = N_thaw,inorg + Σ_d N_min

---

## Diagnostics CSV

`arctic_monthly_diagnostics_w_temp<ssp>_1850_2100.csv` has one row per month and is the main input of the analysis scripts:

| Column | Symbol | Unit |
|---|---|---|
| `N_min_pg_monthly` | N_min | Pg N month⁻¹ |
| `N_inorg_pg_monthly` | N_inorg | Pg N month⁻¹ |
| `N_thaw_inorg_pg_monthly` | N_thaw,inorg | Pg N month⁻¹ |
| `N_thaw_pg` | N_thaw (annual, repeated in each month) | Pg N yr⁻¹ |
| `N_thaw_org_pg` | N_thaw,org at the end of the year | Pg N |
| `xi_T_mean_monthly` | ξ_T (depth-weighted mean) | – |
| `xi_T_pool_weighted_mean` | ξ_T, weighted by the organic pool | – |
| `xi_theta_mean_monthly` | ξ_θ | – |
| `xi_env_pool_weighted_mean` | ξ_env, weighted by the organic pool | – |
| `xi_env_depth_unweighted_mean` | ξ_env, unweighted mean over depth | – |

CSVs from earlier versions used other column names (`mineralised_*`, `total_inorg_*`, `pre_thaw_inorg_available`, `organic_pool_remaining_pg`, `k_*`). The analysis scripts rename these automatically when they read the file.

---

## Requirements

- R (≥ 4.2)
- Packages: `terra`, `sf`, `dplyr`, `tidyr`, `readr`, `ggplot2`, `zoo`, `patchwork`, `rnaturalearth`

```r
install.packages(c("terra", "sf", "dplyr", "tidyr", "readr", "ggplot2",
                   "zoo", "patchwork", "rnaturalearth"))
```

A single run of `4D_min_models.R` (or `4D_min_extended.R`, `4D_min_fixT.R`) handles monthly, depth-resolved rasters for 250 years. It takes several hours and needs a lot of memory, so it is best run on a cluster, one job per SSP and model.

---

## Citation

If you use this code, please cite the manuscript (reference to be added on publication).

## Licence

<!-- add a licence, e.g. MIT or CC BY 4.0 -->
