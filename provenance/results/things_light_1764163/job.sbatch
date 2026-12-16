#!/bin/bash
#SBATCH --job-name=rar-things-light
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/things_light_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/things_light_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/things_light.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/things_light_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
target=$p/things_meta_1764128
git -C "$repo" archive "$rev" provenance/tools/{things_light,vla_angst_light,vla_angst_metadata}.py "$target"/{screen.csv,geometry.csv,artifacts.sha256} "$p"/things_hi_1764139/{summary.csv,pairs.csv,artifacts.sha256} "$p"/things_sky/sky.csv | tar -xf -
(cd "$target"; sha256sum -c --ignore-missing artifacts.sha256)
(cd "$p"/things_hi_1764139; sha256sum -c --ignore-missing artifacts.sha256)
sha256sum "$p"/*/*.csv provenance/tools/*.py > parents.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/things_light.py /home/kjhan/BackUP/rar/data/things/s4g_20261216
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 manifest.csv pairs.csv summary.csv > artifacts.sha256
echo THINGS_LIGHT_COMPLETE > COMPLETE
