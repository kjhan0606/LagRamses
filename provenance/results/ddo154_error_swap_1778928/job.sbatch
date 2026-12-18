#!/bin/bash
#SBATCH --job-name=ddo154-swap
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_error_swap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_error_swap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full RAR commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo154_error_swap.sbatch")
root=$base/analysis/ddo154_error_swap_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
git -C "$repo" archive "$revision" provenance/tools/ddo154_error_swap.py provenance/results/{ddo154_force_grid_1749719/bends.json,ddo154_observed_1778230/rings.csv,rar_pilot_algebraic_1778919/joint.csv} | tar -x
echo "$revision" > revision.txt
cp "$0" job.sbatch
sha256sum provenance/tools/*.py provenance/results/*/* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB provenance/tools/ddo154_error_swap.py > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 swap.csv report.txt > artifacts.sha256
echo PILOT_ALGEBRAIC_COMPLETE > COMPLETE
