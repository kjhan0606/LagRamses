#!/bin/bash
#SBATCH --job-name=rar-qwidthratio
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_widthratio_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_widthratio_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_widthratio_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_widthratio.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/qumond_widthratio.py" > qumond_widthratio.py
git -C "$repo" show "$1:provenance/tools/qumond_timefields.py" > qumond_timefields.py
for n in 256 512;do
    if [[ $n == 256 ]];then src=qumond_frozenwidth_1756430;else src=qumond_widthfine_1756448;fi
    source_dir="$base/analysis/$src"
    (cd "$source_dir"; grep -Fxq DIAGNOSTIC_ONLY COMPLETE; sha256sum -c --status results.sha256)
    cmp "$source_dir/vectors.csv" <(git -C "$repo" show "$1:provenance/results/$src/vectors.csv")
    cp "$source_dir/vectors.csv" "$n.csv"
    sha256sum "$source_dir/results.sha256" "$source_dir/vectors.csv" >> parents.sha256
done
cmp "$base/analysis/qumond_frozenwidth_1756430/parents.sha256" "$base/analysis/qumond_widthfine_1756448/parents.sha256"
sha256sum -c --status parents.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB qumond_widthratio.py > summary.txt
sha256sum -c --status parents.sha256
sha256sum *.py > sources.sha256
sha256sum job.sbatch sources.sha256 parents.sha256 revision.txt summary.txt pairs.csv ratios.csv > results.sha256
echo DIAGNOSTIC_ONLY > COMPLETE
