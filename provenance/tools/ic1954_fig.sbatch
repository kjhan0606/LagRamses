#!/bin/bash
#SBATCH --job-name=rar-ic1954-fig
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_fig_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_fig_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ic1954_fig.sbatch)
out=$base/ic1954_fig_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Intensity and static midplanes only. No measured velocity, new dump or backup." >policy.txt
show tools/ic1954_fig.py >fig.py
show results/ic1954_shape_1793956/shape.json >shape.json
show results/ic1954_sky_1793983/sky.json >sky.json
export MPLCONFIGDIR="$out/mpl"
sha256sum job.sbatch revision.txt policy.txt fig.py shape.json sky.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB fig.py >report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 report.txt orientation.pdf orientation.png >artifacts.sha256
echo IC1954_GEOMETRY_PLOT_COMPLETE > COMPLETE
