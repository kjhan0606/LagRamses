#!/bin/bash
#SBATCH --job-name=rar-g434-vector
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_vector_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_vector_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_vector.sbatch)
out=$base/g434_vector_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo "Read accelerations in matched Group 434 regions. No dumps or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/g434_vector.py >plot.py
src=results/g434_align_1795033
for f in summary.csv windows.csv; do
    show "$src/$f" >"$f"
    show "$src/artifacts.sha256" |grep -F "  $f" >>inputs.sha256
done
sha256sum --strict --status -c inputs.sha256
export MPLCONFIGDIR=$out/mpl
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum job.sbatch revision.txt policy.txt plot.py inputs.sha256 alignment.pdf alignment.png >artifacts.sha256
echo G434_VECTOR_FIGURE >COMPLETE
