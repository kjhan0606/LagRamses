#!/bin/bash
#SBATCH --job-name=rar-qimpulse
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_impulse_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_impulse_%j.err
set -euo pipefail
umask 077
module purge
repo=$PWD
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/qumond_fresh_1755163
target=$base/analysis/qumond_impulse_$SLURM_JOB_ID
mkdir "$target"
cmp "$0" <(git show "$1:provenance/tools/qumond_impulse.sbatch")
cp "$0" "$target/job.sbatch"
cd "$target"
echo "$1" > revision.txt
for tool in qumond_impulse qumond_pad qumond_fresh_edges qumond_peak qumond_remap_fft qumond_remap_source paired_composite; do
    git -C "$repo" show "$1:provenance/tools/$tool.py" > "$tool.py"
done
git -C "$repo" show "$1:provenance/results/qumond_kicks_1755327/tables.sha256" > tables.sha256
echo '7f203f41c9a57a0563369404e7b8b61ddf5c96ba53a9fc44f9d167226c4cc5a3  tables.sha256' | sha256sum -c --status
grep -E '  seed/((composite|sinks)_epoch_000(0[6-9]|1[0-5])|sink_step_0000[3-7])' tables.sha256 | sed 's|  seed/|  |' > selected.sha256
test "$(wc -l < selected.sha256)" = 25
while read -r hash file; do cp "$parent/seed/$file" .; done < selected.sha256
sha256sum -c --status selected.sha256
git -C "$repo" show "$1:provenance/results/qumond_edges_1755381/edges.json" > edges.json
echo 'd5860acc9ef0628028cacea8b2592fde9f4abd0d9c2554d7d8a3c19c7d61c597  edges.json' | sha256sum -c --status
git -C "$repo" show "$1:provenance/results/qumond_pad_1755472/pad.json" > pad.json
echo '3b2020251cd1c877cb187c5455b19a7790e93c2ef83bdf2d0e23002d4541b70e  pad.json'|sha256sum -c --status
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB qumond_impulse.py > impulse.json
sha256sum -c --status selected.sha256
sha256sum *.py > sources.sha256
sha256sum job.sbatch sources.sha256 selected.sha256 revision.txt impulse.json > results.sha256
echo PASS > COMPLETE
