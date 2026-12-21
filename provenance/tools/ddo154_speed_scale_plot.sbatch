#!/bin/bash
#SBATCH --job-name=rar-ddo154-scaleplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_scaleplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_scaleplot_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo154_speed_scale_plot.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_speed_scale_plot_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
src=provenance/results/ddo154_speed_scale_1801968
for name in rings.csv scores.csv; do git -C "$repo" show "$rev:$src/$name" >"$name"; done
git -C "$repo" show "$rev:provenance/tools/ddo154_speed_scale_plot.py" >plot.py
export MPLCONFIGDIR="$out/mpl" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB plot.py . --box 40 --mesh 128
sha256sum revision.txt plot.py rings.csv scores.csv ddo154_speed_scale.{png,pdf} >artifacts.sha256
echo DDO154_SPEED_FIGURE_RENDERED > COMPLETE
