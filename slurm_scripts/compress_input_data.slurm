#!/bin/bash
#SBATCH --job-name=compress_nc
#SBATCH --chdir=/storage/homefs/lo21q255/coding_first_chapter
#SBATCH --time=06:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --output=logs/compress_nc_%j.out
#SBATCH --error=logs/compress_nc_%j.err
#SBATCH --partition=cpu-invest

# Investment account
#SBATCH --account=invest
#SBATCH --qos=job_icpu-stocker
# ============================================================
# Makes a compressed copy (lossless, deflate level 4) of every NetCDF file in
# input_data/, in input_data/compressed/, with the same subfolders and file names:
#   input_data/ALD_585/Nor_regrid_filled.nc -> input_data/compressed/ALD_585/Nor_regrid_filled.nc
# The originals are NOT changed.
#
# Each copy is checked with cdo diffn; a copy whose data differ from the
# original is deleted and reported. Copies that already exist are skipped,
# so the job can simply be submitted again if it runs out of time.
#
# Submit (the job runs in the project folder, set with --chdir above):
#   sbatch slurm_scripts/compress_input_data.slurm
# Check the result in logs/compress_nc_<jobid>.out
# ============================================================

# ---- cdo and nccopy (nccopy comes with the netCDF dependency of CDO) ----
module load CDO/2.4.4-gompi-2024a

for tool in cdo nccopy; do
  command -v $tool >/dev/null || { echo "ERROR: $tool not found in this job. Load it above (module or conda)."; exit 1; }
done
echo "cdo:    $(command -v cdo)"
echo "nccopy: $(command -v nccopy)"

out_root=compressed                       # inside input_data/
skip_dirs="old_unused"                    # folders not copied

cd input_data || exit 1
mkdir -p "$out_root"

n_ok=0; n_skip=0; n_fail=0
while IFS= read -r -d '' f; do
  f=${f#./}
  target="$out_root/$f"
  if [ -e "$target" ]; then
    echo "exists already: $target"; n_skip=$((n_skip + 1)); continue
  fi
  mkdir -p "$(dirname "$target")"
  tmp="${target%.nc}.tmp_compress.nc"

  if ! nccopy -d 4 -s "$f" "$tmp"; then
    echo "FAILED (nccopy): $f"; rm -f "$tmp"; n_fail=$((n_fail + 1)); continue
  fi

  # identical = cdo diffn exits without error and reports no differing records
  # (this CDO version prints a "N of M records differ" line only if something differs)
  out=$(cdo diffn "$f" "$tmp" 2>&1); status=$?
  res=$(echo "$out" | grep -E "records? differ|Error|Abort|not found" | tail -1)
  if [ $status -eq 0 ] && { [ -z "$res" ] || echo "$res" | grep -qE "^[[:space:]]*0 of"; }; then
    mv "$tmp" "$target"
    echo "ok: $f  ($(du -h "$f" | cut -f1) -> $(du -h "$target" | cut -f1))"; n_ok=$((n_ok + 1))
  else
    echo "CHECK FAILED, copy deleted: $f   (cdo exit status $status)"
    echo "$out" | tail -5 | sed 's/^/    | /'
    rm -f "$tmp"; n_fail=$((n_fail + 1))
  fi
done < <(find . -name "*.nc" -not -name "*.tmp_compress.nc" -not -path "./$out_root/*" \
           $(for d in $skip_dirs; do printf -- "-not -path ./%s/* " "$d"; done) -print0)

echo
echo "copied: $n_ok | already there: $n_skip | failed: $n_fail"
echo "Originals:  $(du -sh --exclude="$out_root" . | cut -f1)"
echo "Compressed: $(du -sh "$out_root" | cut -f1)"
