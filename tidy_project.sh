#!/bin/bash
# ============================================================
# tidy_project.sh
#
# Moves the existing outputs of the analysis scripts into the new folder
# structure (config.R), so that nothing has to be rerun:
#   graphs/main_text/            Figures 2-6
#   graphs/supplementary/        Figures S1-S13
#   graphs/additional_graphs/<script>/   all other figures
#   analysis/<script>/           tables (csv), caches (rds), GeoTIFFs
#
# Run from the project folder:
#   bash tidy_project.sh          # dry run: only prints what it would do
#   bash tidy_project.sh go       # really moves the files
#
# Nothing is deleted or overwritten: if a file already exists at the target,
# it is left where it is and reported. Old folders are removed only when
# they are empty afterwards.
# ============================================================

set -u
GO=0; [ "${1:-}" = "go" ] && GO=1
[ -d R_scripts ] || { echo "Run this from the project folder (the one with R_scripts/)"; exit 1; }
[ $GO -eq 1 ] && echo "=== Moving files ===" || echo "=== DRY RUN (nothing is moved; run 'bash tidy_project.sh go' to move) ==="

MAIN=graphs/main_text
SUPP=graphs/supplementary
EXTRA=graphs/additional_graphs
skipped=0
MOVED="|"      # items already handled (so the dry run does not list them twice)

# move one file or folder into a target folder (never overwrites)
mvto() {
  local src="$1" dst="$2"
  [ -e "$src" ] || return 0
  case "$MOVED" in *"|$src|"*) return 0 ;; esac
  MOVED="$MOVED$src|"
  local target="$dst/$(basename "$src")"
  # folder that exists at the target already (e.g. single/): merge it file by file
  if [ -d "$src" ] && [ -d "$target" ]; then
    local x
    for x in "$src"/* "$src"/.[!.]*; do [ -e "$x" ] && mvto "$x" "$target"; done
    return 0
  fi
  if [ -e "$target" ]; then
    if [ -f "$src" ] && [ -f "$target" ] && cmp -s "$src" "$target"; then
      echo "  identical copy at target, removing old one: $src"
      [ $GO -eq 1 ] && rm "$src"
      return 0
    fi
    echo "  SKIP (different file of the same name at target): $src -> $dst/"; skipped=$((skipped + 1)); return 0
  fi
  echo "  $src -> $dst/"
  if [ $GO -eq 1 ]; then mkdir -p "$dst" && mv "$src" "$dst/"; fi
}

# old output folder of each script (folder:script); where two folders hold the same
# file, the first one listed wins (analysis/ALD_analysis is newer than ALD_analysis)
OLD="diagnostic_csv_analysis_models_latest:analysis_csv_models
inorg_maps:N_inorg_change_maps
analysis_N_inorg:N_inorg_change_maps
N_mass_balance_models:N_mass_balance_models
diagnostic_csv_analysis_biome:flux_comparison
analysis/ALD_analysis:ALD_models_plot
ALD_analysis:ALD_models_plot
analysis_thawed_N:analysis_N_thaw
temp_attribution:4D_min_fixT_analysis
N_thaw_check:N_thaw_check"

# folders that held figures directly (old fig_dir / map_dir)
FIG_FOLDERS="graphs new_graphs diagnostic_csv_analysis_models_latest analysis_N_inorg N_mass_balance_models diagnostic_csv_analysis_biome temp_attribution"

# ---- 1. figures of the paper ----
MAIN_FIGS="Fig2_zstar Fig3_Nthaw Fig4_Ninorg_with_maps_anomaly Fig_N_fate_PgN N_flux_comparison_by_biome_Tg_yr"
SUPP_FIGS="Fig1_biomes_profiles Fig_ALD_individual_models_by_SSP FigS_zstar_pd_SSP245 map_zstar_bias_by_model
Fig_thawed_N_models_by_SSP_present FigS_Nthaw_pd_SSP245 FigS_Ninorg_pd_SSP245 FigS_Ninorg_components_per_m2_anomaly
FigS_Nthaw_inorg_per_m2_models_by_SSP_anomaly FigS_Nthaw_org_anomaly FigS_xi_env_anomaly FigS_temp_attribution_anomaly
N_flux_comparison_by_biome_g_m2_yr"

echo; echo "--- 1. Paper figures ---"
for f in $MAIN_FIGS; do for d in $FIG_FOLDERS; do for e in pdf png; do
  mvto "$d/$f.$e" "$MAIN"; done; done; done
for f in $SUPP_FIGS; do for d in $FIG_FOLDERS; do for e in pdf png; do
  mvto "$d/$f.$e" "$SUPP"; done; done; done
# schematic.pdf (Figure 1): put it into graphs/main_text/ yourself

# ---- 2. old figure folders without their own script folder ----
echo; echo "--- 2. Other figures from graphs/ (ALD_models_plot.R) and new_graphs/ ---"
# graphs/ itself: loose files and single/ came from ALD_models_plot.R
for x in graphs/*; do
  case "$x" in "$MAIN"|"$SUPP"|"$EXTRA") continue ;; esac
  mvto "$x" "$EXTRA/ALD_models_plot"
done
# new_graphs/: ALD time series (Fig_ALD*, Fig2_ALD*) and the rest from analysis_N_thaw.R
if [ -d new_graphs ]; then
  for x in new_graphs/Fig_ALD* new_graphs/Fig2_ALD*; do mvto "$x" "$EXTRA/ALD_models_plot"; done
  for x in new_graphs/*; do mvto "$x" "$EXTRA/analysis_N_thaw"; done
fi

# ---- 3. tables and the remaining figures of each old output folder ----
echo; echo "--- 3. Tables -> analysis/<script>/, other figures -> $EXTRA/<script>/ ---"
while IFS=: read -r d s; do
  [ -d "$d" ] || continue
  echo "[$d -> $s]"
  for x in "$d"/*; do
    [ -e "$x" ] || continue
    case "$x" in
      *.csv|*.rds|*.txt)   mvto "$x" "analysis/$s" ;;
      *.tif|*.tiff)        mvto "$x" "analysis/$s/geotiff" ;;
      */cache)             mvto "$x" "analysis/$s" ;;
      */geotiff)           mvto "$x" "analysis/$s" ;;
      *)                   mvto "$x" "$EXTRA/$s" ;;    # pdf, png, single/, slides/, ...
    esac
  done
done <<< "$OLD"

# ---- 4. remove old folders that are now empty ----
echo; echo "--- 4. Empty old folders ---"
for d in diagnostic_csv_analysis_models_latest inorg_maps analysis_N_inorg N_mass_balance_models \
         diagnostic_csv_analysis_biome ALD_analysis analysis/ALD_analysis analysis_thawed_N \
         temp_attribution N_thaw_check new_graphs; do
  [ -d "$d" ] || continue
  if [ $GO -eq 1 ]; then
    find "$d" -depth -type d -empty -delete 2>/dev/null
    [ -d "$d" ] && echo "  NOT empty, kept: $d (check what is left)" || echo "  removed: $d"
  else
    echo "  would remove if empty afterwards: $d"
  fi
done

echo
[ $skipped -gt 0 ] && echo "$skipped item(s) skipped because a file of that name is already at the target."
[ $GO -eq 1 ] && echo "Done." || echo "Dry run finished. Check the list, then run:  bash tidy_project.sh go"