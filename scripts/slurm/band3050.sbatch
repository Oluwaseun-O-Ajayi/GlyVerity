#!/bin/bash
#SBATCH --job-name=glyverity_band3050
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
# Species in the 30-50 ppm exchangeability band of the seven report-mode runs, with their
# co-eluting confident partner, and the species-per-ppm profile. All output, this job's log
# included, goes to one folder for a single copy to the PC.
# Usage (from the repository folder): sbatch scripts/slurm/band3050.sbatch
set -euo pipefail
source "$HOME/venvs/lcms/bin/activate"
cd "$SLURM_SUBMIT_DIR"
echo "job $SLURM_JOB_ID on $(hostname), $(date); commit $(git rev-parse --short HEAD)"
IN="$HOME/glyverity_data/results/fld_set_report"
OUT="$HOME/glyverity_data/results/band3050_report"
mkdir -p "$OUT"
TABLES=()
for t in fetuin_2ab ifnb_2ab ifnb_proa_a ifnb_proa_b igg_rfms_ctr igg_rfms_ring14 pxd078897_ms113; do
  f="$IN/$t/census/census_features.tsv"
  if [ -s "$f" ]; then
    TABLES+=("$f")
    python -u scripts/band_species.py "$f" --top 60 > "$OUT/${t}_band3050.txt"
  else
    echo "missing: $f"
  fi
done
python -u scripts/band_profile.py "${TABLES[@]}" > "$OUT/band_profile.txt"
wc -l "$OUT"/*.txt
echo "finished $(date)"
cp "$SLURM_SUBMIT_DIR/glyverity_band3050.$SLURM_JOB_ID.out" "$OUT/" 2>/dev/null || true
