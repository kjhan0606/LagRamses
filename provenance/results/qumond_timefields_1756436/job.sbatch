#!/bin/bash
#SBATCH --job-name=rar-qtimefields
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_timefields_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_timefields_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_timefields_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_timefields.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/qumond_timefields.py" > qumond_timefields.py
eight=$base/runs/qumond_l8_from_1755941
(cd "$eight"
 test -f REVIEW_REQUIRED && test ! -f COMPLETE
 echo '09ebe51b65b0d00abb7f00ce2f344f60723e4c69b1b21ae6c44efa8dfb07c333  inputs.sha256'|sha256sum -c --status
 echo '19d08ec0ba0fb01de98dae9e59ae941d2c868ea174393c43feaccf53c1178752  l8/seed/run.log'|sha256sum -c --status
 test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 l8/seed/run.log)" = 7
 grep -q 'nonpositive raw evolving gas internal energy' l8/seed/run.log
 test "$(awk '/\*\*\* DIAG/{exit} /RAR_QUMOND_EVOLVE_END_V1/{n++} END{print n}' l8/seed/run.log)" = 7
 grep -Fxq 'liveeight=7b4096b1882fcbc2b702cbeaed2185d99edf6239 1756061' revisions.txt
 sha256sum -c --status inputs.sha256)
sha256sum "$eight"/{inputs.sha256,l8/seed/{run.log,composite_epoch_00014_leaf.tsv,gravity_kicks_0000{0..7}.tsv}} > parents.sha256
half=$base/runs/qumond_l8_half_from_1756061
flat=$base/runs/qumond_l8_flat_from_1756061
grep -Fxq 'eighthalf=214334abfd47772280e3eb52aea6412cd4425531 1756109' "$half/revisions.txt"
grep -Fxq 'eightflat=7e8fd5ac1c2dcafdd3eed475c4545a4b57f423c9 1756212' "$flat/revisions.txt"
for d in "$eight" "$half" "$flat";do
  (cd "$d"; sha256sum -c --status inputs.sha256
   if test -f COMPLETE;then sha256sum -c --status results.sha256 l8/tables.sha256;else test -f REVIEW_REQUIRED;fi)
  sha256sum "$d"/{inputs.sha256,revisions.txt,l8/seed/{run.log,composite_epoch_00000_leaf.tsv,gravity_kicks_*.tsv,particles_epoch_*.tsv,sinks_epoch_*.tsv,composite_epoch_*_leaf.tsv}} >> parents.sha256
done
sha256sum -c --status parents.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB qumond_timefields.py "$eight" "$half" "$flat" > summary.txt
sha256sum -c --status parents.sha256
sha256sum *.py > sources.sha256
sha256sum job.sbatch sources.sha256 parents.sha256 revision.txt summary.txt states.csv changes.csv > results.sha256
echo DIAGNOSTIC_ONLY > COMPLETE
