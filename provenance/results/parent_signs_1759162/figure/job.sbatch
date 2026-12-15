#!/bin/bash
#SBATCH --job-name=rar-sign-figure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/parent_sign_figure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/parent_sign_figure_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/parent_sign_figure.sbatch")
d=$base/analysis/parent_sign_figure_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Read-only z49 transfer and signed power comparison. No GRAFIC or RAMSES outputs." > policy.txt
src=$base/analysis/parent_signs_1759162
(cd "$src"
 echo 'c2ae413ef398204bb8e1d825b63ac57146fb3182efcd7bf503f1fd7a756004f4  artifacts.sha256'|sha256sum --status -c
 sha256sum -c --status artifacts.sha256 inputs.sha256)
git -C "$repo" show "$rev:provenance/tools/parent_sign_figure.py" > parent_sign_figure.py
cp "$src"/{radial.npz,normalization.json,spectra.json,parent_signs.py} .
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1 MPLCONFIGDIR=$d/mpl
unset PYTHONPATH LD_LIBRARY_PATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
"$py" -EB parent_signs.py
for name in correlations shifts replay;do cmp "$name.csv" "$src/$name.csv";done
"$py" -EB parent_sign_figure.py
sha256sum job.sbatch revision.txt policy.txt *.py *.npz *.json *.csv *.tex *.pdf > artifacts.sha256
echo PARENT_FIGURE > COMPLETE
