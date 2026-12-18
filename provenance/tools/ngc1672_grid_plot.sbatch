#!/bin/bash
#SBATCH --job-name=rar-1672-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_grid_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_grid_plot_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND/analysis
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=$base/ngc1672_grid_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc1672_grid_plot.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/ngc1672_grid_plot.py" > plot.py
job=${2:-1777428}
[[ $job =~ ^[0-9]+$ ]]
ln -s "$base/ngc1672_frame_check_$job" source
echo "$job" > frame_job.txt
(cd source;grep -Fxq NGC1672_FRAMES_CHECKED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
sha256sum source/artifacts.sha256 > inputs.sha256
export MPLCONFIGDIR="$out/cache" MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB plot.py > summary.json
sha256sum job.sbatch revision.txt frame_job.txt plot.py inputs.sha256 summary.json grid.{pdf,png} > artifacts.sha256
echo NGC1672_PLOT_VERIFIED > COMPLETE
