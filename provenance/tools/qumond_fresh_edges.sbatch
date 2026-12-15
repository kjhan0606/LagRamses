#!/bin/bash
#SBATCH --job-name=rar-qedges
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_edges_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_edges_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_edges_$SLURM_JOB_ID
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_fresh_edges.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
for tool in qumond_fresh_edges qumond_remap_fft qumond_remap_source paired_composite; do
    git -C "$repo" show "$1:provenance/tools/$tool.py" > "$tool.py"
done
git -C "$repo" show "$1:provenance/results/qumond_kicks_1755327/tables.sha256" > tables.sha256
echo '7f203f41c9a57a0563369404e7b8b61ddf5c96ba53a9fc44f9d167226c4cc5a3  tables.sha256' | sha256sum -c --status
grep -E '  seed/(composite|sinks)_epoch_000(06|11|16)' tables.sha256 | sed 's|  seed/|  |' > selected.sha256
test "$(wc -l < selected.sha256)" = 6
cp "$parent"/seed/{composite_epoch_000{06,11,16}_leaf,sinks_epoch_000{06,11,16}}.tsv .
sha256sum -c --status selected.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB qumond_fresh_edges.py > edges.json
sha256sum -c --status selected.sha256
sha256sum *.py > sources.sha256
sha256sum job.sbatch sources.sha256 selected.sha256 revision.txt edges.json > results.sha256
echo PASS > COMPLETE
