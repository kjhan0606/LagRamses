#!/bin/bash
#SBATCH --job-name=rar-eso-fine
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/eso_pair_fine_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/eso_pair_fine_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/eso_pair_fine.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/eso_pair_fine_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/eso_pair_public \
    provenance/results/eso_pair_forces_1751856/products/contrasts.csv | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
parent=$base/eso_pair_sources_1751832
grep -Fxq ESO_PAIR_SOURCES_COMPLETE "$parent/COMPLETE"
grep -Fxq e656352e0635ff25610e653dcc03d43fc6fc00fd "$parent/revision.txt"
(cd "$parent"; sha256sum -c --status artifacts.sha256)
sha256sum "$parent/artifacts.sha256" > parents.sha256
input=$parent/products
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/test_eso_pair.py
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/eso_pair_ml.py "$input" products 512 1
sha256sum -c --status parents.sha256
(cd "$parent"; sha256sum -c --status artifacts.sha256)
sha256sum revision.txt output_policy.txt job.sbatch products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo ESO_PAIR_FINE_COMPLETE > COMPLETE
