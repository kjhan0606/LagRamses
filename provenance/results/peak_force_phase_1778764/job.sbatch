#!/bin/bash
#SBATCH --job-name=rar-phase-force
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_phase_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_force_phase_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_force_phase.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for p in peak_force_phase peak_particle_phase peak_force_kernel ramses_snapshot_units;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
git -C "$repo" show "$1:provenance/results/peak_cut13_localforce_1778547/forces.csv" > forces.csv
sha256sum *.py forces.csv > inputs.sha256
ln -s "$base/runs/peak_zoom_lepoch_1776871" l14
ln -s "$base/runs/peak_cut13_lcdm_1778200" l13
grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l14/COMPLETE
grep -Fxq CUT13_LCDM_EARLY_VERIFIED l13/COMPLETE
for d in l13 l14;do
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,summary.json} >> inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_force_phase.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json phase.npz > artifacts.sha256
echo PHASE_FORCE_VERIFIED > COMPLETE
