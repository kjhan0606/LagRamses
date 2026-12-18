#!/bin/bash
#SBATCH --job-name=rar-camb-power
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_camb_power_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_camb_power_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/analysis/qumond_z99_initial_1758428
out=$base/analysis/peak_camb_power_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_camb_power.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_camb_power.py" > check.py
git -C "$repo" show "$1:provenance/results/peak_seed_force_modes_1780986/summary.json" > reference.json
git -C "$repo" show "$1:provenance/results/qumond_z99_l13_transfer_1767533/camb_binaries.sha256" > binaries.sha256
(cd "$parent";sha256sum -c --strict --status "$out/binaries.sha256")
export RAR_TC_HMIN=1e-9 RAR_INIT_HMIN=1e-9
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 PYTHONPATH="$parent/source"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB -c 'import camb;print(camb.__file__)' |grep -Fx "$parent/source/camb/__init__.py"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB check.py > power.log
sha256sum revision.txt job.sbatch check.py reference.json binaries.sha256 result.json > artifacts.sha256
echo CAMB_POWER_VERIFIED > COMPLETE
