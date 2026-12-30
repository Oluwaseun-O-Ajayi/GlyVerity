#!/bin/bash
#SBATCH --job-name=glyverity_diac
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
# Di-O-acetyl-NeuAc test (DEVLOG 59): MS2 of the acetyl forms and their fucosylated parents in the
# DD033 AmF runs, with the mono- and di-O-acetyl-NeuAc oxonium ions added.
# Usage (from the repository folder): sbatch scripts/slurm/diacetyl_ms2.sbatch
# Output: ~/glyverity_data/results/diacetyl_ms2_send.tar.gz
set -euo pipefail
source "$HOME/venvs/lcms/bin/activate"
cd "$SLURM_SUBMIT_DIR"
R=~/glyverity_data/results
S=$R/diacetyl_ms2_send
rm -rf "$S"; mkdir -p "$S"
echo "glyverity commit $(git rev-parse --short HEAD) on $(hostname)" | tee "$S/README.txt"
for rep in 01 02 03; do
  f=~/glyverity_data/raw/PXD078897_DD033/DD033_MS_Glycans_05ug_ul_Vial5_AmF_77to67B_${rep}.mzML
  [ -s "$f" ] || { echo "missing: $f" | tee -a "$S/README.txt"; continue; }
  python -u scripts/ms2_precursor_ions.py "$f" \
    --mass 2284.8728 2472.9412 2764.0367 2388.9201 2680.0155 \
    --ions 274.0921 292.1027 316.1027 334.1133 358.1133 376.1238 657.2349 699.2455 741.2561 \
    --isotopes 2 > "$S/AmF_${rep}.txt"
  echo "done AmF_${rep}: $(head -1 "$S/AmF_${rep}.txt")" | tee -a "$S/README.txt"
done
tar -czf "$R/diacetyl_ms2_send.tar.gz" -C "$R" diacetyl_ms2_send
ls -lh "$R/diacetyl_ms2_send.tar.gz"
