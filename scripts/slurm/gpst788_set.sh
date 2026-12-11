#!/bin/bash
# Census of the GPST000788 procainamide runs (MOBILion SLIM + Agilent 6546 Q-TOF, MS1 only,
# no fluorescence), one job per mzML with identical settings, then one gather job that packs
# logs, 15-30 / 30-50 ppm band lists and a digest into ~/glyverity_data/results/gpst788_TAG_send.tar.gz.
# Runs, sample types and windows come from data/catalog/gpst788_runs.tsv (dextran ladders are
# left out). First pass: each window is the whole time range held in the file (run_summary), so
# the confident glycans themselves show where to set the final windows.
# Noise 100 follows the other Agilent Q-TOF run (zenodo 4705546 fetuin); max shift is the default.
# Usage (from the repository folder): bash scripts/slurm/gpst788_set.sh TAG [extra census options]
set -euo pipefail
TAG="${1:?give a tag, e.g. base}"; shift
D=~/glyverity_data
M=$D/raw/GPST000788/mzml
OUT=$D/results/gpst788_$TAG
T=data/catalog/gpst788_runs.tsv
ids=()
while IFS=$'\t' read -r file sample group w0 w1 inc; do
  [ "$inc" = yes ] || continue
  f="$M/$file"
  [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }
  name=${file%.mzML}; name=${name//\[result\]/}
  ids+=("$(sbatch --parsable scripts/slurm/census.sbatch "$f" "$OUT/$name/census" \
    --label ProA --window "$w0" "$w1" --noise 100 --series-detail "$@")")
done < <(tail -n +2 "$T")
n=${#ids[@]}
[ "$n" -gt 0 ] || { echo "no runs submitted" >&2; exit 1; }
dep=$(IFS=:; echo "${ids[*]}")
sbatch --dependency=afterany:$dep --export=ALL,TAG="$TAG",IDS="${ids[*]}" scripts/slurm/gpst788_gather.sbatch
echo "$n census jobs: ${ids[*]}"
