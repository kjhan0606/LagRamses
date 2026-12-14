#!/bin/bash
#SBATCH --job-name=rar-ddo154-pressure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_pressure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_pressure_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo154_pressure_bends.sbatch")
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/ddo154_pressure_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 16777216
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
for name in ddo154_pressure_bends rar_shared_ring_box; do
    git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$revision:provenance/results/ddo154_force_grid_1749625/bends.json" > bends.json
cp /home/kjhan/BackUP/rar/data/littlethings/iorio2017/ddo154_onlinetab.txt iorio.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpu-bind=cores env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B ddo154_pressure_bends.py
sha256sum pressure.json revision.txt job.sbatch > artifacts.sha256
sha256sum --quiet -c artifacts.sha256
printf 'DDO154_PRESSURE_COMPLETE\n' > COMPLETE
