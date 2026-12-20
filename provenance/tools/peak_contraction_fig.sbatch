#!/bin/bash
#SBATCH --job-name=rar-flow-figure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_contraction_fig_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_contraction_fig_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_contraction_fig.sbatch)
out=$base/analysis/peak_contraction_fig_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
show tools/peak_contraction_fig.py >plot.py
for job in 1792212 1792213;do
    site=l_PP
    if [[ $job == 1792213 ]];then site=q_PP;fi
    dir=peak_shell_contraction_$job
    (cd "$base/analysis/$dir"
     grep -Fxq "CONTRAST_TERMS_VERIFIED $site early" COMPLETE
     grep -Fxq 077b2ef8bd9e9395e0a13290b5e28a4b73111db6 revision.txt
     cmp artifacts.sha256 <(show "results/$dir/artifacts.sha256")
     cmp peak_shell_contraction.py <(show tools/peak_shell_contraction.py)
     sha256sum --strict --status -c artifacts.sha256)
    show "results/$dir/summary.json" >"$site.json"
    cmp "$site.json" "$base/analysis/$dir/summary.json"
done
export MPLCONFIGDIR=$PWD/mpl
/home/kjhan/miniconda3/bin/python -IsB plot.py >summary.json
sha256sum job.sbatch revision.txt plot.py *.json contraction.{pdf,png} >artifacts.sha256
echo EARLY_CONTRACTION_FIGURE >COMPLETE
