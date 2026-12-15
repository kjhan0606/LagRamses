#!/bin/bash
#SBATCH --job-name=rar-n13bounds
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/n13bounds_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/n13bounds_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/n13bounds.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/n13bounds_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{n13bounds,lvhis_na}.py | tar -xf -
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for id in "${@:2}"; do
    [[ $id =~ ^[0-9]+$ ]]
    run=$base/ngc1313_$id
    grep -Fxq NGC1313_COMPLETE "$run/COMPLETE"
    (cd "$run"; sha256sum -c --status artifacts.sha256 parents.sha256)
    sha256sum "$run/artifacts.sha256" >> parents.sha256
    mkdir "$id"
    (cd "$id"; srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B ../provenance/tools/n13bounds.py "$run" > summary.txt)
done
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 */bounds.csv */summary.txt > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo N13BOUNDS_COMPLETE > COMPLETE
