#!/bin/bash
#SBATCH --job-name=rar-q-child
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_child_limit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_child_limit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/qumond_child_limit.sbatch")
root=$base/analysis/qumond_child_limit_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:patch/lagRamses/qumond_child_limit.inc" > qumond_child_limit.f90
for f in qumond_child_replay.py;do
    git -C "$repo" show "$1:provenance/tools/$f" > "$f"
done
cp "$base"/runs/qumond_seed_1753155/off/gas_regrid_00002_{before,after}.tsv .
sha256sum -c - <<'HASH'
ea0f9aec9d6ce40b01bd70c1fdae770b52785c2b72428ce25f5d8f6844300bf6  gas_regrid_00002_after.tsv
49c0bc618dce891c685bd519341abfb1114186e712b696274a7b1e2009e7bbd0  gas_regrid_00002_before.tsv
HASH
sha256sum *.tsv *.f90 *.py job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1
gfortran --version > compiler.txt
for opt in 0 3;do
    gfortran -O"$opt" -Wall -shared -fPIC qumond_child_limit.f90 -o limit.so
    /home/kjhan/miniconda3/bin/python -B qumond_child_replay.py > "report$opt.json"
done
cmp report0.json report3.json
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 compiler.txt report*.json > results.sha256
echo COMPLETE > COMPLETE
