#!/bin/bash
#SBATCH --job-name=rar-g451-transplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_translation_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_translation_plot_%j.err
# Reuse the statistics of the periodic translations. No snapshot I/O.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
id=$2
[[ $rev =~ ^[0-9a-f]{40}$ && $id =~ ^[0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_translation_plot.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_translation_plot_$SLURM_JOB_ID
src=$base/analysis/g451_translation_$id
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
export MPLCONFIGDIR=$out/matplotlib
echo "$rev" >revision.txt
cp "$0" job.sbatch
grep -Eq '^G451_TRANSLATION_VERIFIED (history|control)$' "$src/COMPLETE"
test ! -e "$src/FAILED"
(cd "$src";sha256sum --strict --status -c artifacts.sha256)
cmp "$src/g451_translation.py" <(show g451_translation.py)
sha256sum "$src"/{COMPLETE,artifacts.sha256,selection.json,conditional.csv} >parents.sha256
cp "$src"/{selection.json,conditional.csv} .
show g451_translation_plot.py >plot.py
sha256sum revision.txt job.sbatch plot.py parents.sha256 selection.json conditional.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB plot.py
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum revision.txt job.sbatch parents.sha256 inputs.sha256 target.csv paired.csv initial_density.pdf initial_density.png >artifacts.sha256
echo G451_TRANSLATION_PLOT_VERIFIED >COMPLETE
