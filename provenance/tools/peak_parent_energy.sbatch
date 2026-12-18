#!/bin/bash
#SBATCH --job-name=rar-energy100
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_energy_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_energy_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
case "$2" in
    minuslong) root=$base/runs/peak_parent_qepoch_minmod_minuslong_1777188 ;;
    long_retry) root=$base/runs/peak_long_retry_1778502 ;;
    grid6) root=$base/runs/peak_grid_long_1779568 ;;
    grid7) root=$base/runs/peak_grid_long_1779569 ;;
    minmod_flip_[qn]) [[ $3 =~ ^[0-9]+$ ]]; root=$base/runs/peak_parent_${2##*_}epoch_minmod_flip_$3 ;;
    minmod_fine_q) [[ $3 =~ ^[0-9]+$ ]]; root=$base/runs/peak_parent_qepoch_minmod_fine_$3 ;;
    minmod_q) root=$base/runs/peak_parent_qepoch_minmod_1774530 ;;
    minmod_n) [[ $3 =~ ^[0-9]+$ ]]; root=$base/runs/peak_parent_nepoch_minmod_$3 ;;
    failed_q) root=$base/runs/peak_parent_qepoch_1772914 ;;
    q) root=$base/runs/peak_parent_qepoch_1773594 ;;
    old_n) root=$base/runs/peak_parent_nepoch_1773038 ;;
    n) root=$base/runs/peak_parent_nepoch_1773595 ;;
    *) exit 2 ;;
esac
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_energy.sbatch")
out=$base/analysis/peak_parent_energy_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
echo "$root" > parent.txt
cp "$0" job.sbatch
if [[ $2 == failed_q ]]; then
    (cd "$root"; sha256sum --strict --status -c inputs.sha256)
    files=("$root"/{rank_0.log,rank_12.log,inputs.sha256})
else
    flag=${2#old_}
    if [[ $2 == minmod_* ]]; then
        flag=${2##*_}
        grep -Fxq ' slope_type=1' "$root/effective.nml"
    fi
    case "$2" in
        long_retry) marker=LONG_REPLAY_VERIFIED ;;
        minuslong) marker=Q100_EPOCH_VERIFIED ;;
        grid6|grid7) marker="GRID_LONG_VERIFIED ${2#grid} target" ;;
        *) marker="${flag^^}100_EPOCH_VERIFIED" ;;
    esac
    (cd "$root"; grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    files=("$root"/{summary.json,artifacts.sha256,rank_0.log,output_00001/{info_00001.txt,data_00001.h5}})
fi
git -C "$repo" archive "$rev" provenance/tools/{peak_parent_energy,ramses_snapshot_units}.py tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py | tar xf -
sha256sum job.sbatch revision.txt parent.txt "${files[@]}" tests/*.py provenance/tools/*.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH PYTHONPATH="$out/tests:$out/provenance/tools" /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_parent_energy.py "$root" "$2" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 summary.json revision.txt job.sbatch gas.tsv parent.txt > artifacts.sha256
echo ENERGY_CHECKED > COMPLETE
