#!/bin/bash
#SBATCH --job-name=rar-qprefixsites
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_prefixsites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_prefixsites_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_prefixsites_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_prefixsites.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
for tool in qumond_eightsites qumond_sitehistory qumond_liveparts qumond_pad qumond_fresh_edges qumond_peak qumond_remap_fft qumond_remap_source paired_composite; do
    git -C "$repo" show "$1:provenance/tools/$tool.py" > "$tool.py"
done
git -C "$repo" show "$1:provenance/results/qumond_kicks_1755327/tables.sha256" > tables.sha256
echo '7f203f41c9a57a0563369404e7b8b61ddf5c96ba53a9fc44f9d167226c4cc5a3  tables.sha256' | sha256sum -c --status
live=$base/runs/qumond_livepad_1755254
(cd "$parent"
 echo '854bfb539a92a8b857fe00674f634d30bf9523d07abcfdc0ccd2796cfe0de968  results.sha256'|sha256sum -c --status
 sha256sum -c --status results.sha256 inputs.sha256 logs.sha256 "$target/tables.sha256")
(cd "$live"
 echo 'da4e624d50c1e4fa8e4673b284b7fdf02cd7b88aa6f966fd0992528c0a175828  results.sha256'|sha256sum -c --status
 sha256sum -c --status results.sha256 inputs.sha256 l{5,6}/tables.sha256)
sha256sum "$parent/results.sha256" "$live/results.sha256" tables.sha256 > parents.sha256
git -C "$repo" show "$1:provenance/results/qumond_livecheck_1755551/live.json" > baseline.json
echo 'ccd2c37131a01ab1a23d1c87090ab069326f8eb7058dd090a8bf2d21a2302e71  baseline.json' >> parents.sha256
sha256sum -c --status parents.sha256
seven=$base/runs/qumond_l7_from_1755533
(cd "$seven"
 grep -Fxq LIVESEVEN_EXECUTED COMPLETE
 grep -Fxq 'liveseven=4d78034fbab281fd26d5a035b4d49e6130b68c1a 1755941' revisions.txt
 sha256sum -c --status results.sha256 inputs.sha256 l7/tables.sha256)
sha256sum "$seven/results.sha256" >> parents.sha256
git -C "$repo" show "$1:provenance/results/qumond_liveparts_1755882/vectors.csv" > prior.csv
echo '227d23af0f86acd35730485465b1efb5927823f0d0ec0ef1be6dbb386c168602  prior.csv' >> parents.sha256
sha256sum -c --status parents.sha256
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
sha256sum "$eight"/{inputs.sha256,l8/seed/{run.log,particle_step_0000{1,2,3,4}.tsv,particles_epoch_000{06,08,10}.tsv,sinks_epoch_00010.tsv}} >> parents.sha256
git -C "$repo" show "$1:provenance/results/qumond_sitehistory_1756029/common.csv" > old.csv
echo '054c288d7de8a177cc0e57253c278f6976cf0dbf889095479aa7952421de539f  old.csv' >> parents.sha256
sha256sum -c --status parents.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB qumond_eightsites.py "$live" "$seven" "$eight" > summary.txt
sha256sum -c --status parents.sha256
sha256sum *.py > sources.sha256
sha256sum job.sbatch sources.sha256 parents.sha256 revision.txt summary.txt common.csv native.csv > results.sha256
echo PREFIX_ONLY > COMPLETE
