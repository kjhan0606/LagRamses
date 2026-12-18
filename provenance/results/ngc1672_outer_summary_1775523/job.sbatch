#!/bin/bash
#SBATCH --job-name=rar-1672-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_outer_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_outer_summary_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=$1
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
script=provenance/tools/ngc1672_outer_summary.sbatch
inputs=provenance/results/mhongoose_dr3_screen_inputs
reference=provenance/results/mhongoose_ngc1672_outer_1766068
cmp "$0" <(git -C "$repo" show "$rev:$script")
out=$base/analysis/ngc1672_outer_summary_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ngc1672_outer_summary.py" > check.py
for id in 1775499 1775501 1775522 1775503; do
 d=$base/analysis/ngc1672_outer_gas_$id
 rev_expected=cd6f52e0
 if [[ $id == 1775522 ]]; then rev_expected=16aac9a0; fi
 (cd "$d";grep -qx NGC1672_OUTER_GAS_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256;grep -q "^$rev_expected" revision.txt)
 cp "$d/forces.csv" "$id.csv"
done
 grep "directional audit" "$base/logs/ngc1672_outer_gas_1775522.out" > directional.txt
test "$(wc -l < directional.txt)" -eq 20
sha256sum *.csv check.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB check.py
sha256sum job.sbatch revision.txt inputs.sha256 directional.txt summary.json > artifacts.sha256
echo VERIFIED > COMPLETE
