#!/bin/bash
#SBATCH --job-name=rar-iv-hplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_hplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_hplot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_hplot.sbatch)
src=$base/analysis/iv_iso_1894930
grep -Fxq IV_ISO_VERIFIED "$src/COMPLETE"
test ! -e "$src/FAILED"
cmp "$src/job.sbatch" <(show tools/iv_iso.sbatch)
(cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/analysis/iv_hplot_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read 1894930 compact tables only. No evolution, snapshots or backups." >policy.txt
cp "$src"/{profiles.csv,summary.json} .
cp "$src/artifacts.sha256" parent.sha256
show tools/iv_hplot.py >iv_hplot.py
sha256sum *.py *.txt job.sbatch parent.sha256 profiles.csv summary.json >inputs.sha256
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
mkdir "$MPLCONFIGDIR"
/home/kjhan/miniconda3/bin/python -sB iv_hplot.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt parent.sha256 inputs.sha256 comparison.pdf comparison.png level.json >artifacts.sha256
echo IV_HPLOT_VERIFIED >COMPLETE
