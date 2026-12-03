#!/bin/bash
# Submit the four Nov 23 FLD-validation runs (fetuin 2-AB, IFN-beta 2-AB, IFN-beta ProA a/b)
# with one set of settings. Settings were rebuilt on 2026-12-03 from DEVLOG entries
# (window, noise, max-shift, lag), because the original command lines were not recorded.
# Usage (from the repository folder): bash scripts/slurm/fld_set.sh TAG [extra census options]
#   e.g. bash scripts/slurm/fld_set.sh base
#        bash scripts/slurm/fld_set.sh c2h8n --carriers Na,K,NH4,C2H8N
set -euo pipefail
TAG="${1:?give a tag, e.g. base}"; shift
D=~/glyverity_data
M=$D/mzml/PXD077477
T=$D/traces/PXD077477
OUT=$D/results/fld_set_$TAG
for f in "$D/raw/zenodo_4705546/MASOP00220_AB_CRL_07JAN2021_Fetuin_001.d" \
         "$M/20231212_R27T_2AB_40C_600-2500.mzML" "$M/20231212_R27T_PROC_40C_600-2500.mzML" \
         "$M/20231120_R27T_PROC_40C.mzML"; do
  [ -e "$f" ] || { echo "missing: $f" >&2; exit 1; }
done
sbatch scripts/slurm/census.sbatch "$D/raw/zenodo_4705546/MASOP00220_AB_CRL_07JAN2021_Fetuin_001.d" \
  "$OUT/fetuin_2ab/census" --label 2-AB --window 15 50 --lag auto --series-detail "$@"
sbatch scripts/slurm/census.sbatch "$M/20231212_R27T_2AB_40C_600-2500.mzML" "$OUT/ifnb_2ab/census" \
  --label 2-AB --window 22 78 --noise 500 --max-shift 15 --lag auto \
  --fld-csv "$T/20231212_R27T_2AB_40C_600-2500_UV1.csv" --fld-column Emission_1 --series-detail "$@"
sbatch scripts/slurm/census.sbatch "$M/20231212_R27T_PROC_40C_600-2500.mzML" "$OUT/ifnb_proa_a/census" \
  --label ProA --window 22 78 --noise 500 --max-shift 15 --lag auto \
  --fld-csv "$T/20231212_R27T_PROC_40C_600-2500_UV1.csv" --fld-column Emission_1 --series-detail "$@"
sbatch scripts/slurm/census.sbatch "$M/20231120_R27T_PROC_40C.mzML" "$OUT/ifnb_proa_b/census" \
  --label ProA --window 22 78 --noise 500 --max-shift 15 --lag auto \
  --fld-csv "$T/20231120_R27T_PROC_40C_UV1.csv" --fld-column Emission_1 --series-detail "$@"
