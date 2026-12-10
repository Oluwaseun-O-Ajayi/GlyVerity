#!/bin/bash
# Gather one fld_set run (logs, FLD tables, 30-50 ppm band lists, and confident-species
# comparisons against a baseline tag) into a single archive for one copy to the PC.
# Usage (from the repository folder, after all jobs of TAG have finished):
#   bash scripts/slurm/collect.sh TAG [BASELINE_TAG]
# Output: ~/glyverity_data/results/TAG_send.tar.gz
set -uo pipefail
TAG="${1:?give the tag, e.g. fix3}"; BASE="${2:-}"
R=~/glyverity_data/results
S=$R/${TAG}_send
rm -rf "$S"; mkdir -p "$S"
for f in ~/GlyVerity/glyverity_census.*.out ~/glyverity_census.*.out; do
  [ -f "$f" ] && grep -q "fld_set_${TAG}/" "$f" && cp "$f" "$S/"
done
echo "logs copied: $(ls "$S" | wc -l) (7 expected)"
for t in fetuin_2ab ifnb_2ab ifnb_proa_a ifnb_proa_b igg_rfms_ctr igg_rfms_ring14; do
  f=$R/fld_set_$TAG/$t/census/fld_validation.tsv
  [ -s "$f" ] && cp "$f" "$S/${t}_fld_validation.tsv" || echo "missing: $f"
done
python scripts/band_species.py $R/fld_set_$TAG/igg_rfms_ctr/census/census_features.tsv \
  $R/fld_set_$TAG/igg_rfms_ring14/census/census_features.tsv \
  $R/fld_set_$TAG/pxd078897_ms113/census/census_features.tsv > "$S/band3050.txt"
if [ -n "$BASE" ]; then
  for t in igg_rfms_ctr igg_rfms_ring14 pxd078897_ms113; do
    a=$R/fld_set_$BASE/$t/census/census_features.tsv; b=$R/fld_set_$TAG/$t/census/census_features.tsv
    python scripts/compare_confident.py "$a" "$b" > "$S/${t}_${BASE}_vs_${TAG}.txt"
    python scripts/compare_confident.py "$b" "$a" > "$S/${t}_${TAG}_vs_${BASE}.txt"
  done
fi
tar -czf "$R/${TAG}_send.tar.gz" -C "$R" "${TAG}_send"
ls "$S"; ls -lh "$R/${TAG}_send.tar.gz"
