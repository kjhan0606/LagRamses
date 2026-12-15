#!/bin/bash
#SBATCH --job-name=rar-d13-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo133_walls_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/plot_ddo133_walls_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/plot_ddo133_walls.sbatch")
root=$base/plot_ddo133_walls_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/plot_ddo133_walls.py" > run.py
a=$base/ddo133_walls_1754208
b=$base/ddo133_wall_profiles_1754221
(cd "$a";grep -Fxq DDO133_WALLS_COMPLETE COMPLETE;grep -Fxq 82063f76a38e5acf07770c6cee937ab47392a495 revision.txt;sha256sum -c --status artifacts.sha256)
(cd "$b";grep -Fxq DDO133_WALL_PROFILES_COMPLETE COMPLETE;grep -Fxq 82ea964ea8e9f3c4fe6fa47a99995d1eef85c85a revision.txt;sha256sum -c --status artifacts.sha256)
cp "$a/products/changes.csv" fit.csv
for width in 11 16.5;do cp "$b/products/$width/changes.csv" "$width.csv";done
sha256sum *.csv job.sbatch revision.txt run.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=$root/mpl
/home/kjhan/miniconda3/bin/python -B run.py > analysis.log
sha256sum -c --status inputs.sha256
sha256sum analysis.log walls.pdf walls.png inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
