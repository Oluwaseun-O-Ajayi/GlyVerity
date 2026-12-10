#!/bin/bash
# Submit the reference runs with one set of settings: the six FLD-validation runs (fetuin 2-AB,
# IFN-beta 2-AB, IFN-beta ProA a/b, IgG RFMS control/Ring14) and the PXD078897 RFMS run (no FLD). Settings were rebuilt on 2026-12-03 from DEVLOG entries
# (window, noise, max-shift, lag), because the original command lines were not recorded.
# GPST000705: window 8-40 (void excluded), lag matched by hand on five IgG peaks (2026-11-28).
# Usage (from the repository folder): bash scripts/slurm/fld_set.sh TAG [extra census options]
#   e.g. bash scripts/slurm/fld_set.sh base
#        bash scripts/slurm/fld_set.sh c2h8n --carriers Na,K,NH4,Ca,C2H8N
set -euo pipefail
TAG="${1:?give a tag, e.g. base}"; shift
D=~/glyverity_data
M=$D/mzml/PXD077477
T=$D/traces/PXD077477
G=$D/raw/GPST000705
R=$D/mzml/PXD078897/MS113_AfliberceptRFMS_noSPE_Final_30minGr_40C_02.mzML
OUT=$D/results/fld_set_$TAG
for f in "$D/raw/zenodo_4705546/MASOP00220_AB_CRL_07JAN2021_Fetuin_001.d" \
         "$M/20231212_R27T_2AB_40C_600-2500.mzML" "$M/20231212_R27T_PROC_40C_600-2500.mzML" \
         "$M/20231120_R27T_PROC_40C.mzML" "$G/23_C014_IgG_CTR.mzML" "$G/12_P163_IgG_Ring14.mzML" \
         "$G/channels_ctr/23_C014_IgG_CTR_UV1.csv" "$G/channels_ring14/12_P163_IgG_Ring14_UV1.csv" \
         "$R"; do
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
sbatch scripts/slurm/census.sbatch "$G/23_C014_IgG_CTR.mzML" "$OUT/igg_rfms_ctr/census" \
  --label RFMS --window 8 40 --noise 3000 --max-shift 10 --lag 0.253 \
  --fld-csv "$G/channels_ctr/23_C014_IgG_CTR_UV1.csv" --fld-column Emission_1 --series-detail "$@"
sbatch scripts/slurm/census.sbatch "$G/12_P163_IgG_Ring14.mzML" "$OUT/igg_rfms_ring14/census" \
  --label RFMS --window 8 40 --noise 3000 --max-shift 10 --lag 0.243 \
  --fld-csv "$G/channels_ring14/12_P163_IgG_Ring14_UV1.csv" --fld-column Emission_1 --series-detail "$@"
sbatch scripts/slurm/census.sbatch "$R" "$OUT/pxd078897_ms113/census" \
  --label RFMS --window 1 35 --noise 3000 --max-shift 10 --series-detail "$@"
