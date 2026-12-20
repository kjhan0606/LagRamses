#!/bin/bash
#SBATCH --job-name=rar-fire-qfigure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qfigure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qfigure_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(show tools/rar_fire_qfigure.sbatch)
out=$base/analysis/rar_fire_qfigure_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind m11q tests using archived mock signals and control apertures. No target spectra, simulations or snapshots. 1 GiB disk allowance.' >policy.txt
d=$base/analysis/rar_fire_qcontrast_1796144
cmp "$d/artifacts.sha256" <(show results/rar_fire_qcontrast_1796144/artifacts.sha256)
(cd "$d";grep -Fxq J124433_CONTRAST_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$d"/{design.json,kernel.csv,separation.csv} .
show tools/rar_fire_qfigure.py >figure.py
sha256sum figure.py *.csv design.json job.sbatch revision.txt policy.txt >inputs.sha256
export MPLCONFIGDIR=$out/mpl OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB figure.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MOCK_FIGURE_VERIFIED progress.txt
sha256sum figure.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt contrast.pdf contrast.png >artifacts.sha256
echo J124433_MOCK_FIGURE_VERIFIED >COMPLETE
