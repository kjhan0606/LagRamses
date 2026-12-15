#!/bin/bash
#SBATCH --job-name=rar-qkicks
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_kicks_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_kicks_%j.err
set -euo pipefail
umask 077
module purge
module load intel/tbb/2022.3
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_kicks_$SLURM_JOB_ID
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_fresh_kicks.sbatch")
cp "$0" "$target/job.sbatch"
git show "$1:provenance/tools/qumond_fresh_kicks.py" > "$target/audit.py"
git show "$1:provenance/tools/rar_native_particles.py" > "$target/rar_native_particles.py"
cd "$parent"
sha256sum {seed,empty,original/prior}/{sink_step_*,sinks_epoch_*,composite_epoch_*_leaf}.tsv > "$target/tables.sha256"
echo '854bfb539a92a8b857fe00674f634d30bf9523d07abcfdc0ccd2796cfe0de968  results.sha256' | sha256sum -c --status
sha256sum -c --status results.sha256 inputs.sha256 logs.sha256
cd "$target"
echo "$1" > revision.txt
OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -EB audit.py > kicks.json
(cd "$parent"; sha256sum -c --status "$target/tables.sha256")
sha256sum job.sbatch tables.sha256 rar_native_particles.py audit.py revision.txt kicks.json > results.sha256
echo PASS > COMPLETE
