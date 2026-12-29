#!/bin/bash
#SBATCH --job-name=glyverity_oacms2
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=%x.%j.out
# MS2 check of the entrapment discoveries explained as O-acetyl glycans (DEVLOG 57): sialic acid
# and O-acetyl-sialic acid oxonium ions in MS2 of the acetyl forms and of their parents, in the
# DD033 AmDFA and AmF runs, plus the two unexplained recurring masses.
# Usage (from the repository folder): sbatch scripts/slurm/oacetyl_ms2.sbatch
# Output: ~/glyverity_data/results/oacetyl_ms2_send.tar.gz
set -euo pipefail
source "$HOME/venvs/lcms/bin/activate"
cd "$SLURM_SUBMIT_DIR"
R=~/glyverity_data/results
S=$R/oacetyl_ms2_send
rm -rf "$S"; mkdir -p "$S"
echo "glyverity commit $(git rev-parse --short HEAD)" | tee "$S/README.txt"
M=~/glyverity_data/raw/PXD078897_DD033
# acetyl forms, their parents, and the unexplained 3379.25 (DD033)
MASSES="2284.8728 2472.9412 2764.0367 2242.8622 2388.9201 2680.0155 3379.2548"
for a in Vial2_AmDFA Vial5_AmF; do
  for rep in 01 02 03; do
    f=$M/DD033_MS_Glycans_05ug_ul_${a}_77to67B_${rep}.mzML
    [ -s "$f" ] || { echo "missing: $f" | tee -a "$S/README.txt"; continue; }
    python -u scripts/ms2_precursor_ions.py "$f" --mass $MASSES --oacetyl --isotopes 2 \
      > "$S/${a#*_}_${rep}.txt"
    echo "done ${a#*_}_${rep}: $(head -1 "$S/${a#*_}_${rep}.txt")" | tee -a "$S/README.txt"
  done
done
G=~/glyverity_data/raw/GPST000705
for f in "$G/23_C014_IgG_CTR.mzML" "$G/12_P163_IgG_Ring14.mzML"; do
  [ -s "$f" ] || { echo "missing: $f" | tee -a "$S/README.txt"; continue; }
  b=$(basename "$f" .mzML)
  python -u scripts/ms2_precursor_ions.py "$f" --mass 2200.7520 --oacetyl --isotopes 2 > "$S/$b.txt"
  echo "done $b: $(head -1 "$S/$b.txt")" | tee -a "$S/README.txt"
done
tar -czf "$R/oacetyl_ms2_send.tar.gz" -C "$R" oacetyl_ms2_send
ls -lh "$R/oacetyl_ms2_send.tar.gz"
