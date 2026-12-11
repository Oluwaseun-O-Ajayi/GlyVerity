#!/bin/bash
# Census of the GPST000788 procainamide runs (MOBILion SLIM + Agilent 6546 Q-TOF, MS1 only,
# no fluorescence), one job per mzML with identical settings, then one gather job that packs
# logs, 15-30 / 30-50 ppm band lists and a digest into ~/glyverity_data/results/gpst788_TAG_send.tar.gz.
# The mzML files hold 20.0-40.0 min only (run_summary), so the window is the whole file.
# Noise 100 follows the other Agilent Q-TOF run (zenodo 4705546 fetuin); max shift is the default.
# Usage (from the repository folder): bash scripts/slurm/gpst788_set.sh TAG [extra census options]
set -euo pipefail
TAG="${1:?give a tag, e.g. base}"; shift
D=~/glyverity_data
M=$D/raw/GPST000788/mzml
OUT=$D/results/gpst788_$TAG
n=$(ls "$M"/*.mzML 2>/dev/null | wc -l)
[ "$n" -gt 0 ] || { echo "no mzML in $M" >&2; exit 1; }
ids=()
while IFS= read -r f; do
  name=$(basename "$f" .mzML); name=${name//\[result\]/}
  ids+=("$(sbatch --parsable scripts/slurm/census.sbatch "$f" "$OUT/$name/census" \
    --label ProA --window 20 40 --noise 100 --series-detail "$@")")
done < <(ls "$M"/*.mzML)
dep=$(IFS=:; echo "${ids[*]}")
sbatch --dependency=afterany:$dep --export=ALL,TAG="$TAG",IDS="${ids[*]}" scripts/slurm/gpst788_gather.sbatch
echo "$n census jobs: ${ids[*]}"
