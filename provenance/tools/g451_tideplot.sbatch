#!/bin/bash
#SBATCH --job-name=rar-g451-tideplot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_tideplot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_tideplot_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_tideplot.sbatch)
src=$base/analysis/g451_tides_${2:?}
grep -Fxq G451_TIDES_VERIFIED "$src/COMPLETE"
cmp "$src/job.sbatch" <(show g451_tides.sbatch)
for f in g451_tides g451_env; do cmp "$src/$f.py" <(show "$f.py"); done
(cd "$src"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 sources.sha256)
out=$base/analysis/g451_tideplot_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Compare exterior tidal residuals using tables from $src. No snapshots." >policy.txt
cp "$src/artifacts.sha256" parent.sha256
cp "$src/tides.csv" .
show g451_tideplot.py >g451_tideplot.py
sha256sum job.sbatch *.txt *.py parent.sha256 tides.csv >inputs.sha256
module purge
unset LD_LIBRARY_PATH PYTHONHOME PYTHONPATH PYTHONOPTIMIZE
export MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_tideplot.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch inputs.sha256 revision.txt policy.txt parent.sha256 focus.json sensitivity.csv tides.pdf tides.png >artifacts.sha256
echo G451_TIDEPLOT_VERIFIED >COMPLETE
