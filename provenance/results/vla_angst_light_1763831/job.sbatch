#!/bin/bash
#SBATCH --job-name=rar-angst-light
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/vla_angst_light_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/vla_angst_light_%j.err
set -Eeuo pipefail
umask 077
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=4c9452b7bd83ac2a50a9ad8deeb8253712bb2001
base=/gpfs/kjhan/RAR_QUMOND/analysis
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 134217728
out=$base/vla_angst_light_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
meta=provenance/results/vla_angst_metadata
git -C "$repo" archive "$rev" -- provenance/tools/vla_angst_{metadata,light}.py "$meta"/{screen,s4g_geometry,s4g_inputs}.csv | tar xf -
sha256sum "$meta"/*.csv provenance/tools/*.py > inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EsB provenance/tools/vla_angst_light.py "$meta" "$root/data/vla_angst/s4g" > photometry.txt
sha256sum --quiet -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 astrometry.csv profiles.csv beams.csv photometry.txt > artifacts.sha256
echo ANGST_VELOCITY_BLIND_PHOTOMETRY_CHECKED > COMPLETE
