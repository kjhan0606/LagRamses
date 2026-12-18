#!/bin/bash
#SBATCH --job-name=rar-flip-ic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_flip_ic_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
mode=${2:-flip}
case $mode in
    flip) marker=LONG_PHASE_REVERSED ;;
    long|minuslong) marker=${mode^^}_ONLY ;;
    *) exit 2 ;;
esac
out=$base/initial_conditions/peak_${mode}_ic_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 2147483648
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_flip_ic.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_flip_ic.py" > peak_flip_ic.py
ref=$base/runs/peak_parent_qepoch_minmod_1774530
(cd "$ref";grep -Fxq Q100_EPOCH_VERIFIED COMPLETE;grep '  ic8/' inputs.sha256|sha256sum --strict --status -c -)
ln -s "$ref/ic8" original
sha256sum peak_flip_ic.py original/ic_* > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_flip_ic.py "$mode" > summary.json
for f in original/ic_pvar_*;do ln -s "../$f" "ic8/${f##*/}";done
sha256sum --strict --status -c inputs.sha256
sha256sum ic8/ic_* > products.sha256
test "$(wc -l < products.sha256)" = 7
sha256sum job.sbatch revision.txt inputs.sha256 products.sha256 summary.json > artifacts.sha256
echo "$marker" > COMPLETE
