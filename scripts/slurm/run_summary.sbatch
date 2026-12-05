#!/bin/bash
#SBATCH --job-name=run_summary
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=%x.%j.out
# Acquisition summary (time range, scan counts, MS1 TIC per minute) of the mzML files given.
# Usage (from the repository folder): sbatch scripts/slurm/run_summary.sbatch OUTFILE run1.mzML [run2.mzML ...]
set -euo pipefail
source "$HOME/venvs/lcms/bin/activate"
cd "$SLURM_SUBMIT_DIR"
OUT="$1"; shift
mkdir -p "$(dirname "$OUT")"
python -u scripts/run_summary.py "$@" | tee "$OUT"
