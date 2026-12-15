#!/bin/bash
#SBATCH --job-name=rar-qlivecheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_livecheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_livecheck_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_livecheck_$SLURM_JOB_ID
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_livecheck.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
for tool in qumond_livecheck qumond_pad qumond_fresh_edges qumond_peak qumond_remap_fft qumond_remap_source paired_composite; do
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
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB qumond_livecheck.py "$parent" "$live" > live.json
sha256sum *.py > sources.sha256
sha256sum job.sbatch sources.sha256 parents.sha256 revision.txt live.json > results.sha256
echo PASS > COMPLETE
