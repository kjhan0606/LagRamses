#!/bin/bash
#SBATCH --job-name=rar-lvhis_cov
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lvhis_cov_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lvhis_cov_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lvhis_outer.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/lvhis_cov_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{lvhis_cov,lvhis_outer,lvhis_na}.py provenance/results/{lvhis_outer_1760979,lvhis_beams_1760971/resolution.csv,lvhis_1759922/screen.csv,lvhis_outer_inputs} | tar -xf -
maps=/home/kjhan/BackUP/rar/data/lvhis_beams
sed "s|  |  $maps/|" provenance/results/lvhis_outer_inputs/maps.sha256 > parents.sha256
sha256sum -c --status parents.sha256
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/lvhis_cov.py "$maps" > summary.txt
sha256sum -c --status parents.sha256
for file in rings.csv screen.csv; do cmp "$file" "provenance/results/lvhis_outer_1760979/$file"; done
sha256sum audit.csv revision.txt job.sbatch parents.sha256 summary.txt rings.csv screen.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo LVHIS_COV_COMPLETE > COMPLETE
