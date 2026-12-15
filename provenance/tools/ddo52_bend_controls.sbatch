#!/bin/bash
#SBATCH --job-name=rar-ddo52-controls
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_bend_controls_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_bend_controls_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ddo52_bend_controls.sbatch")
[[ $2 =~ ^[0-9]+$ ]]
src=$base/ddo52_amr_gap_$2
(cd "$src";grep -Fxq COMPLETE COMPLETE;sha256sum -c --status inputs.sha256;sha256sum -c --status results.sha256)
root=$base/ddo52_bend_controls_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/ddo52_bend_controls.py" > controls.py
cp "$src"/{extent128.json,extent256.json,gaps.csv} .
if [[ $2 != 1753713 ]];then
    cp "$src"/{extent512.json,native.csv} .
fi
git -C "$repo" show "$1:provenance/results/ddo52_force_grid_1630196/resolution_rings.csv" > resolution_rings.csv
sha256sum *.json *.csv controls.py job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B controls.py > analysis.log
sha256sum -c --status inputs.sha256
sha256sum reference.csv controls.csv partition.csv analysis.log inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
