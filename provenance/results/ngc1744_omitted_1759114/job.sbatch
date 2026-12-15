#!/bin/bash
#SBATCH --job-name=rar-1744-omitted
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_omitted_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1744_omitted_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1744_omitted.sbatch")
root=$base/analysis/ngc1744_omitted_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
module purge
echo "$rev" > revision.txt
cp "$0" job.sbatch
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONOPTIMIZE=0
ref=provenance/results/ngc1744_oval_1758197
tools=provenance/tools
git -C "$repo" archive "$rev" "$tools/ngc1744_histories.py" "$tools/ngc1744_increment.py" "$tools/ngc1744_omitted.py" "$ref/artifacts.sha256" "$ref/products/rings.csv" "$ref/products/selected.csv" | tar -xf -
(cd "$ref"; grep -E ' products/(rings|selected).csv$' artifacts.sha256 | sha256sum -c --status)
sha256sum "$ref/products/"{selected,rings}.csv "$tools/"ngc1744_{increment,histories,omitted}.py > parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B "$tools/ngc1744_omitted.py"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 decisions.csv summary.csv > artifacts.sha256
echo NGC1744_OMITTED_ONLY > COMPLETE
