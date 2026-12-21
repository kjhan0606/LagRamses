#!/bin/bash
#SBATCH --job-name=rar-hg-vertical
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/hg_vertical_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/hg_vertical_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/hg_vertical_$SLURM_JOB_ID
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/hg_vertical.sbatch)
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in maps.sha256 screen.csv; do show "results/halogas_1762090/$f" >"$f"; done
cp /home/kjhan/BackUP/rar/data/mhongoose/w1_screen/s4g.csv catalog.csv
echo '335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357  catalog.csv' | sha256sum -c --status
show tools/hg_vertical.py >measure.py
/home/kjhan/miniconda3/bin/python -sB measure.py
sha256sum catalog.csv maps.sha256 screen.csv >inputs.sha256
sha256sum job.sbatch revision.txt measure.py widths.csv inputs.sha256 >artifacts.sha256
echo PROJECTED_WIDTHS_MEASURED >COMPLETE
