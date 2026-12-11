#!/bin/bash
#SBATCH --job-name=gpst788_gather
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=%x.%j.out
# Gather the GPST000788 census runs of one tag (submitted by gpst788_set.sh) into one archive.
set -uo pipefail
source "$HOME/venvs/lcms/bin/activate"
cd "$SLURM_SUBMIT_DIR"
R=$HOME/glyverity_data/results
IN=$R/gpst788_$TAG
S=$R/gpst788_${TAG}_send
rm -rf "$S"; mkdir -p "$S"
for id in $IDS; do cp glyverity_census.$id.out "$S/" 2>/dev/null || echo "missing log $id"; done
for d in "$IN"/*/census; do
  run=$(basename "$(dirname "$d")")
  if [ -s "$d/census_features.tsv" ]; then
    python scripts/band_species.py "$d/census_features.tsv" --lo 30 --hi 50 --top 60 > "$S/${run}_band3050.txt"
    python scripts/band_species.py "$d/census_features.tsv" --lo 15 --hi 30 --top 60 > "$S/${run}_band1530.txt"
  else
    echo "missing: $d/census_features.tsv"
  fi
done
python scripts/census_digest.py "$S"/glyverity_census.*.out > "$S/digest.tsv"
cp "$SLURM_SUBMIT_DIR/gpst788_gather.$SLURM_JOB_ID.out" "$S/" 2>/dev/null
tar -czf "$R/gpst788_${TAG}_send.tar.gz" -C "$R" "gpst788_${TAG}_send"
ls "$S" | wc -l; ls -lh "$R/gpst788_${TAG}_send.tar.gz"
