#!/bin/bash
#SBATCH --job-name=rar-angst-odd
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_odd_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_odd_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/angst_odd.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/angst_odd_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
git -C "$repo" archive "$rev" provenance/tools/{vla_angst_metadata,ngc2403_external_halo,ngc2403_cpu512_radial_holdout,angst_odd}.py "$p"/angst_field_{1763985,1763986,1763987}/{fields.csv,rays.npz,artifacts.sha256} "$p"/angst_halo_1763999/{halos.csv,artifacts.sha256} "$p"/vla_angst_light_1763831/{beams.csv,artifacts.sha256} "$p"/angst_support_1763907/{pairs.csv,summary.csv,artifacts.sha256} | tar -xf -
for d in "$p"/*; do (cd "$d"; sha256sum -c --ignore-missing artifacts.sha256); done
sha256sum "$p"/*/*.csv "$p"/*/*.npz provenance/tools/*.py > parents.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/angst_odd.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 angles.csv summary.csv > artifacts.sha256
echo ANGST_ODD_COMPLETE > COMPLETE
