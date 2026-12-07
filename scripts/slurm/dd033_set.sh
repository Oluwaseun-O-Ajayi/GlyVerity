#!/bin/bash
# Census of the five PXD078897 DD033 additive runs (replicate 01) with identical settings, FLD
# alignment and validation, then one gather job (after all five end) that writes the band lists
# and packs logs and tables into ~/glyverity_data/results/dd033_TAG_send.tar.gz.
# Settings follow the MS113 run of the same project (RFMS, noise 3000, max shift 10); the window
# 6-46 min is set from the FLD profiles: MS data start at 6 min, glycan peaks run to about 45 min,
# and the 47-48 min rise seen in every run is left out.
# Usage (from the repository folder): bash scripts/slurm/dd033_set.sh TAG REP [extra census options]
#   REP is the replicate number in the file names: 01, 02 or 03
set -euo pipefail
TAG="${1:?give a tag, e.g. base}"; REP="${2:?give the replicate, 01, 02 or 03}"; shift 2
D=~/glyverity_data
M=$D/raw/PXD078897_DD033
T=$D/traces/PXD078897_DD033
OUT=$D/results/dd033_${TAG}_r$REP
ids=()
for a in Vial1_AmAc Vial2_AmDFA Vial3_FA Vial4_DFA Vial5_AmF; do
  run=DD033_MS_Glycans_05ug_ul_${a}_77to67B_${REP}
  for f in "$M/$run.mzML" "$T/${run}_UV1.csv"; do [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }; done
  ids+=("$(sbatch --parsable scripts/slurm/census.sbatch "$M/$run.mzML" "$OUT/${a#*_}/census" \
    --label RFMS --window 6 46 --noise 3000 --max-shift 10 --lag auto \
    --fld-csv "$T/${run}_UV1.csv" --fld-column Emission_1 --series-detail "$@")")
done
dep=$(IFS=:; echo "${ids[*]}")
sbatch --dependency=afterany:$dep --export=ALL,TAG="${TAG}_r$REP",IDS="${ids[*]}" scripts/slurm/dd033_gather.sbatch
echo "census jobs: ${ids[*]}"
