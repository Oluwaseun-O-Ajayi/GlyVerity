#!/bin/bash
# Gather the entrapment test (tag TAG of fld_set.sh and dd033_set.sh) into one archive.
# Usage (from the repository folder, after all jobs have finished):
#   bash scripts/slurm/entrapment_collect.sh TAG
# Output: ~/glyverity_data/results/TAG_entrapment_send.tar.gz
set -uo pipefail
TAG="${1:?give the tag, e.g. entr}"
R=~/glyverity_data/results
S=$R/${TAG}_entrapment_send
rm -rf "$S"; mkdir -p "$S"
dirs=()
for d in "$R/fld_set_$TAG" "$R/dd033_${TAG}_r01" "$R/dd033_${TAG}_r02" "$R/dd033_${TAG}_r03"; do
  [ -d "$d" ] && dirs+=("$d") || echo "missing folder: $d"
done
python scripts/entrapment_table.py "${dirs[@]}" > "$S/entrapment.tsv"
n=0
for d in "${dirs[@]}"; do
  while IFS= read -r f; do
    rel=${f#"$R"/}; rel=${rel%/census/entrapment_hits.tsv}
    cp "$f" "$S/$(echo "$rel" | tr '/' '__')_entrapment_hits.tsv"; n=$((n + 1))
  done < <(find "$d" -name entrapment_hits.tsv)
done
echo "entrapment_hits files: $n (22 expected)"
echo "rows in entrapment.tsv: $(($(wc -l < "$S/entrapment.tsv") - 1)) (22 expected)"
for f in ~/GlyVerity/glyverity_census.*.out ~/glyverity_census.*.out; do
  [ -f "$f" ] && grep -qE "(fld_set_|dd033_)${TAG}(_r0[123])?/" "$f" && cp "$f" "$S/"
done
echo "logs copied: $(ls "$S"/*.out 2>/dev/null | wc -l) (22 expected)"
tar -czf "$R/${TAG}_entrapment_send.tar.gz" -C "$R" "${TAG}_entrapment_send"
ls -lh "$R/${TAG}_entrapment_send.tar.gz"
