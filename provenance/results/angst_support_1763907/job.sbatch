#!/bin/bash
#SBATCH --job-name=rar-angst-support
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_support_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_support_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/angst_support.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/angst_support_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
meta=provenance/results/vla_angst_metadata
ref=provenance/results
light=$ref/vla_angst_light_1763831
gas=$ref/angst_hi0_1763900
sky=$ref/angst_sky_1763883
git -C "$repo" archive "$rev" provenance/tools/{angst_support,vla_angst_metadata}.py "$meta"/{s4g_geometry,screen}.csv "$light"/{beams.csv,artifacts.sha256,inputs.sha256} "$gas"/{artifacts.sha256,maps.csv,calibration.csv} "$sky"/{directions.csv,artifacts.sha256} | tar -xf -
for d in "$gas" "$sky" "$light"; do (cd "$d"; sha256sum -c --ignore-missing artifacts.sha256); done
sha256sum -c --ignore-missing "$light/inputs.sha256"
sha256sum "$meta"/*.csv "$light"/beams.csv "$gas"/*.csv "$sky"/directions.csv provenance/tools/*.py > parents.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/angst_support.py "/home/kjhan/BackUP/rar/data/vla_angst/hi_moment0_20261216" "$meta" "$light" "$gas" "$sky"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 rings.csv pairs.csv summary.csv > artifacts.sha256
echo ANGST_SUPPORT_COMPLETE > COMPLETE
