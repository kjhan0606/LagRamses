#!/bin/bash
#SBATCH --job-name=rar-ddo52-angle
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_angle_split_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_angle_split_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ddo52_angle_split.sbatch")
root=$base/ddo52_angle_split_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" archive "$1" 'provenance/tools/*.py' provenance/results/ddo52_disc_map_20261203 \
    provenance/results/ddo52_stellar_source_20261203/summary.json |tar -x
src=$base/ddo52_bend_controls_$2
[[ $2 =~ ^[0-9]+$ ]]
(cd "$src";grep -Fxq COMPLETE COMPLETE;sha256sum -c --status results.sha256;sha256sum -c --status inputs.sha256)
cp "$src"/{controls.csv,reference.csv} .
sha256sum *.csv job.sbatch revision.txt provenance/results/ddo52_disc_map_20261203/{*.gz,sources.json} provenance/results/ddo52_stellar_source_20261203/summary.json provenance/tools/ddo52_angle_split.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B provenance/tools/ddo52_angle_split.py > analysis.log
sha256sum -c --status inputs.sha256
sha256sum angles.csv analysis.log inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
