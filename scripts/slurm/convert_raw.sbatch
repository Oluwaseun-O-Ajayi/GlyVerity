#!/bin/bash
#SBATCH --job-name=glyverity_convert
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
# Convert every .raw file in a folder to indexed, centroided mzML with ThermoRawFileParser
# (conda env ~/envs/trfp), skipping files already converted. Usage (from the repository folder):
#   sbatch scripts/slurm/convert_raw.sbatch FOLDER
set -euo pipefail
DIR="${1:?give the folder with .raw files}"
ENV="$HOME/envs/trfp"
TRFP=""
for c in thermorawfileparser ThermoRawFileParser ThermoRawFileParser.sh; do
  [ -x "$ENV/bin/$c" ] && { TRFP="$ENV/bin/$c"; break; }
done
[ -n "$TRFP" ] || { echo "ThermoRawFileParser not found in $ENV/bin"; ls "$ENV/bin" | grep -i raw || true; exit 1; }
export PATH="$ENV/bin:$PATH"
echo "job $SLURM_JOB_ID on $(hostname), $(date); converter $TRFP"
shopt -s nullglob
for f in "$DIR"/*.raw; do
  out="${f%.raw}.mzML"
  if [ -s "$out" ]; then echo "present: $out"; continue; fi
  echo "converting $(basename "$f")"
  "$TRFP" -i="$f" -o="$DIR" -f=2 -m=0 || true
  if [ -s "$out" ]; then ls -lh "$out"; else echo "NO mzML for $(basename "$f")"; fail=1; fi
done
echo "finished $(date)"
exit "${fail:-0}"
