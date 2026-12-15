#!/bin/bash
#SBATCH --job-name=rar-qwidecheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_widecheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_widecheck_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_widecheck_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_widecheck.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/qumond_widecheck.py" > qumond_widecheck.py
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
wide=$base/runs/qumond_l8_wide_from_1756061
grep -Fxq 'eightwide=ca58f5e7f2c57478d4f38abf1a99a2b4bc9c0edb 1756258' "$wide/revisions.txt"
cmp "$eight/l8/seed/effective.nml" "$wide/l8/seed/effective.nml"
for d in "$eight" "$wide";do
  (cd "$d"; sha256sum -c --status inputs.sha256
   if test -f COMPLETE;then sha256sum -c --status results.sha256 l8/tables.sha256;else test -f REVIEW_REQUIRED;fi)
  sha256sum "$d"/{inputs.sha256,revisions.txt,l8/seed/{run.log,composite_epoch_00000_leaf.tsv,gravity_kicks_*.tsv}} >> parents.sha256
done
sha256sum -c --status parents.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB qumond_widecheck.py "$eight" "$wide" > summary.txt
sha256sum -c --status parents.sha256
sha256sum *.py > sources.sha256
sha256sum job.sbatch sources.sha256 parents.sha256 revision.txt summary.txt layers.csv pairs.csv > results.sha256
echo DIAGNOSTIC_ONLY > COMPLETE
