#!/bin/bash
#SBATCH --job-name=rar-things-hi
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/things_hi_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/things_hi_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/things_hi.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/things_hi_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
target=$p/things_meta_1764128
git -C "$repo" archive "$rev" provenance/tools/{things_hi,vla_angst_light,vla_angst_metadata}.py "$target"/{screen.csv,geometry.csv,artifacts.sha256} | tar -xf -
(cd "$target"; sha256sum -c --ignore-missing artifacts.sha256)
sha256sum "$target"/*.csv provenance/tools/*.py > parents.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/things_hi.py /home/kjhan/BackUP/rar/data/things/independent_mom0_20261216
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 maps.csv pairs.csv summary.csv > artifacts.sha256
echo THINGS_HI_COMPLETE > COMPLETE
