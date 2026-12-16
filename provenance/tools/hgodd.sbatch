#!/bin/bash
#SBATCH --job-name=rar-hgodd
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/hgodd_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/hgodd_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/hgodd.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/hgodd_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{hgodd,lvhis_na}.py provenance/results/hgpml_1762402/{components.npz,held.csv,artifacts.sha256} provenance/results/hgq_1762368/{forces.npz,artifacts.sha256} | tar -xf -
(cd provenance/results/hgq_1762368 && sha256sum -c --ignore-missing artifacts.sha256)
(cd provenance/results/hgpml_1762402 && sha256sum -c --ignore-missing artifacts.sha256)
sha256sum provenance/results/hgpml_1762402/{components.npz,held.csv} provenance/results/hgq_1762368/forces.npz > parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/hgodd.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv cases.csv > artifacts.sha256
echo HGODD_COMPLETE > COMPLETE
