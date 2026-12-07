#!/bin/bash
#SBATCH --job-name=fld_export
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
# Export the detector traces of every .raw file in a folder with tools/thermo_channels, then print
# the per-minute FLD profile of each run. Usage (from the repository folder):
#   sbatch scripts/slurm/fld_export.sbatch RAW_FOLDER TRACE_FOLDER SUMMARY_FILE
set -euo pipefail
RAW="${1:?raw folder}"; OUT="${2:?trace folder}"; SUM="${3:?summary file}"
mkdir -p "$OUT" "$(dirname "$SUM")"
for f in "$RAW"/*.raw; do bash tools/thermo_channels/run.sh "$f" "$OUT"; done
source "$HOME/venvs/lcms/bin/activate"
python -u scripts/trace_summary.py "$OUT" --column Emission_1 | tee "$SUM"
