#!/bin/bash
#SBATCH --job-name=glyverity_offsetdiag
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
# Rerun the two GPST000705 IgG RFMS runs (default settings, report mode) to print the strongest
# candidate offsets from discovery, then list the 30-50 ppm band species. Everything goes to
# one folder for a single copy to the PC.
# Usage (from the repository folder): sbatch scripts/slurm/offset_diag.sbatch
set -euo pipefail
source "$HOME/venvs/lcms/bin/activate"
cd "$SLURM_SUBMIT_DIR"
echo "job $SLURM_JOB_ID on $(hostname), $(date); commit $(git rev-parse --short HEAD)"
G="$HOME/glyverity_data/raw/GPST000705"
OUT="$HOME/glyverity_data/results/offset_diag"
mkdir -p "$OUT"
for f in "$G/23_C014_IgG_CTR.mzML" "$G/12_P163_IgG_Ring14.mzML" \
         "$G/channels_ctr/23_C014_IgG_CTR_UV1.csv" "$G/channels_ring14/12_P163_IgG_Ring14_UV1.csv"; do
  [ -s "$f" ] || { echo "missing: $f"; exit 1; }
done
python -u scripts/census_run.py "$G/23_C014_IgG_CTR.mzML" "$OUT/igg_rfms_ctr/census" \
  --label RFMS --window 8 40 --noise 3000 --max-shift 10 --lag 0.253 \
  --fld-csv "$G/channels_ctr/23_C014_IgG_CTR_UV1.csv" --fld-column Emission_1 --series-detail \
  > "$OUT/igg_rfms_ctr_census.txt"
python -u scripts/census_run.py "$G/12_P163_IgG_Ring14.mzML" "$OUT/igg_rfms_ring14/census" \
  --label RFMS --window 8 40 --noise 3000 --max-shift 10 --lag 0.243 \
  --fld-csv "$G/channels_ring14/12_P163_IgG_Ring14_UV1.csv" --fld-column Emission_1 --series-detail \
  > "$OUT/igg_rfms_ring14_census.txt"
for t in igg_rfms_ctr igg_rfms_ring14; do
  python -u scripts/band_species.py "$OUT/$t/census/census_features.tsv" --top 60 > "$OUT/${t}_band3050.txt"
done
grep -h -e "strongest candidate" -e "learned offset" -e "30-50 ppm" "$OUT"/*_census.txt
echo "finished $(date)"
cp "$SLURM_SUBMIT_DIR/glyverity_offsetdiag.$SLURM_JOB_ID.out" "$OUT/" 2>/dev/null || true
