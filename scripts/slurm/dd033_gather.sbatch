#!/bin/bash
#SBATCH --job-name=dd033_gather
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=%x.%j.out
# Gather the DD033 census runs of one tag (submitted by dd033_set.sh) into one archive.
set -uo pipefail
source "$HOME/venvs/lcms/bin/activate"
cd "$SLURM_SUBMIT_DIR"
R=$HOME/glyverity_data/results
IN=$R/dd033_$TAG
S=$R/dd033_${TAG}_send
rm -rf "$S"; mkdir -p "$S"
for id in $IDS; do cp glyverity_census.$id.out "$S/" 2>/dev/null || echo "missing log $id"; done
for a in AmAc AmDFA FA DFA AmF; do
  d=$IN/$a/census
  cp "$d/fld_validation.tsv" "$S/${a}_fld_validation.tsv" 2>/dev/null || echo "missing: $d/fld_validation.tsv"
  if [ -s "$d/census_features.tsv" ]; then
    python scripts/band_species.py "$d/census_features.tsv" --lo 30 --hi 50 --top 60 > "$S/${a}_band3050.txt"
    python scripts/band_species.py "$d/census_features.tsv" --lo 15 --hi 30 --top 60 > "$S/${a}_band1530.txt"
  else
    echo "missing: $d/census_features.tsv"
  fi
done
cp "$HOME/glyverity_data/raw/PXD078897_DD033/RFMS_Glycans_PrecursorDatabase.xlsx" "$S/" 2>/dev/null
python scripts/db_overlap.py data/catalog/pxd078897_rfms_glycan_db.tsv "164 mammalian N-glycans" \
  $(for a in AmAc AmDFA FA DFA AmF; do echo "$IN/$a/census/census_features.tsv"; done) > "$S/db_overlap.txt"
cp "$SLURM_SUBMIT_DIR/dd033_gather.$SLURM_JOB_ID.out" "$S/" 2>/dev/null
python scripts/census_digest.py "$S"/glyverity_census.*.out > "$S/digest.tsv"
tar -czf "$R/dd033_${TAG}_send.tar.gz" -C "$R" "dd033_${TAG}_send"
ls "$S"; ls -lh "$R/dd033_${TAG}_send.tar.gz"
