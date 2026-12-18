#!/bin/bash
#SBATCH --job-name=rar-cic-phase
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_particle_phase_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_particle_phase_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_particle_phase_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_particle_phase.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for p in peak_particle_phase ramses_snapshot_units;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
sha256sum *.py > inputs.sha256
ln -s "$base/runs/peak_zoom_lepoch_1776871" l
grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l/COMPLETE
(cd l;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
git -C "$repo" show "$1:provenance/results/peak_gravity_pair_1776909/paired.tsv" > paired.tsv
sha256sum paired.tsv l/artifacts.sha256 >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_particle_phase.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo PARTICLE_PHASE_VERIFIED > COMPLETE
