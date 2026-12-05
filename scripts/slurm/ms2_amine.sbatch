#!/bin/bash
#SBATCH --job-name=glyverity_ms2amine
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
# MS2 of the +C4H11N (+73.0891) and +C2H7N (+45.0578) ions of the four main IgG RFMS glycans
# in GPST000705, with the parent glycans as reference. Six text files go to OUT.
# Usage (from the repository folder): sbatch scripts/slurm/ms2_amine.sbatch
set -euo pipefail
source "$HOME/venvs/lcms/bin/activate"
cd "$SLURM_SUBMIT_DIR"
echo "job $SLURM_JOB_ID on $(hostname), $(date); commit $(git rev-parse --short HEAD)"
RAW="$HOME/glyverity_data/raw/GPST000705"
OUT="$HOME/glyverity_data/results/ms2_amine"
mkdir -p "$OUT"
# fragment ions: [M+H]+ and [M+2H]2+ of the four parents, protonated C4H11N and C2H7N, oxonium ions
ION="1774.7284 887.8678 1936.7838 968.8955 2098.8377 1049.9225 2389.9348 1195.4710 74.0964 46.0651 204.0867 366.1395"
for R in 23_C014_IgG_CTR 12_P163_IgG_Ring14; do
  F="$RAW/$R.mzML"
  ls -lh "$F"
  python -u scripts/ms2_precursor_ions.py "$F" --mass 1846.8102 2008.8656 2170.9195 2462.0166 --ions $ION --ppm 10 > "$OUT/${R}_plus73.txt"
  python -u scripts/ms2_precursor_ions.py "$F" --mass 1818.7789 1980.8343 2142.8882 2433.9853 --ions $ION --ppm 10 > "$OUT/${R}_plus45.txt"
  python -u scripts/ms2_precursor_ions.py "$F" --mass 1773.7211 1935.7765 2097.8304 2388.9275 --ions $ION --ppm 10 > "$OUT/${R}_parents.txt"
done
wc -l "$OUT"/*.txt
echo "finished $(date)"
