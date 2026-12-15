#!/bin/bash
#SBATCH --job-name=rar-qfrozenwidth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_frozenwidth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_frozenwidth_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_frozenwidth_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_frozenwidth.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/qumond_frozenwidth.py" > qumond_frozenwidth.py
for t in qumond_remap_fft qumond_remap_source qumond_timefields paired_composite;do
 git -C "$repo" show "$1:provenance/tools/$t.py" > "$t.py"
done
half=$base/runs/qumond_l8_half_from_1756061
(cd "$half"
 echo '5102da942ad38624141d3d598925794199e6d8c994032ee4c317df3ab84614c4  inputs.sha256' |sha256sum -c --status
 grep -Fxq 'eighthalf=214334abfd47772280e3eb52aea6412cd4425531 1756109' revisions.txt
 sha256sum -c --status inputs.sha256)
sha256sum "$half"/{inputs.sha256,l8/seed/{particles_epoch_00028.tsv,sinks_epoch_00028.tsv,composite_epoch_00028_leaf.tsv,gravity_kicks_00014.tsv}} > parents.sha256
sha256sum -c --status parents.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB qumond_frozenwidth.py "$half/l8/seed" 256 > summary.txt
sha256sum -c --status parents.sha256
sha256sum *.py > sources.sha256
sha256sum job.sbatch sources.sha256 parents.sha256 revision.txt summary.txt widths.csv vectors.csv > results.sha256
echo DIAGNOSTIC_ONLY > COMPLETE
