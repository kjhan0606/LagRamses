#!/bin/bash
#SBATCH --job-name=rar-g480_variance
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_variance_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_variance_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_variance.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/g480_variance_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
git -C "$repo" archive "$rev" provenance/tools/{g480_variance,g480_bins,g480_temp}.py | tar -xf -
sha256sum provenance/tools/*.py > parents.sha256
shift
dirs=()
for label in CONTROL QUARTER EIGHTH; do
    [[ $1 =~ ^[0-9]+$ ]]
    d=/gpfs/kjhan/RAR_QUMOND/runs/g480_bins_run_$1
    grep -Fxq "G480_BINS_${label}_COMPLETE" "$d/COMPLETE"
    grep -Fxq 308ea3b12693123f6828aa85fb990ea781e89983 "$d/revision.txt"
    (cd "$d"; sha256sum -c --status inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{inputs.sha256,artifacts.sha256,zoom/{region,levels,tails}.csv} >> parents.sha256
    dirs+=("$d")
    shift
done
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/g480_variance.py "${dirs[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 history.csv attribution.csv bounds.csv > artifacts.sha256
echo G480_VARIANCE_COMPLETE > COMPLETE
