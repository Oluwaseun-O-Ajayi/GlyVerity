#!/bin/bash
#SBATCH --job-name=glyverity_py
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
# Run one repository script and keep its printed output in a file.
# Usage (from the repository folder): sbatch scripts/slurm/pyjob.sbatch OUTFILE scripts/NAME.py [args]
set -euo pipefail
source "$HOME/venvs/lcms/bin/activate"
cd "$SLURM_SUBMIT_DIR"
OUT="$1"; shift
mkdir -p "$(dirname "$OUT")"
echo "glyverity commit $(git rev-parse --short HEAD); args: $*" | tee "$OUT"
python -u "$@" | tee -a "$OUT"
