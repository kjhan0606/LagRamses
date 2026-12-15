#!/bin/bash
#SBATCH --job-name=rar-q-source
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_remap_source_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_remap_source_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/qumond_remap_source.sbatch")
root=$base/analysis/qumond_remap_source_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
pair=$base/runs/qumond_seed_limited_1753629
(cd "$pair";sha256sum -c --status inputs.sha256;sha256sum -c --status results.sha256)
for name in off on;do
    mkdir "$name"
    cp "$pair/$name"/composite_epoch_0000{1,2,4,5,7,8}_leaf.tsv "$name/"
done
for f in qumond_remap_source paired_composite;do
    git -C "$repo" show "$1:provenance/tools/$f.py" > "$f.py"
done
git -C "$repo" show "$1:provenance/results/qumond_limited_1753639/audit/summary.json" > summary.json
sha256sum *.py */*.tsv summary.json revision.txt job.sbatch > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B qumond_remap_source.py > split.json
sha256sum -c --status inputs.sha256
sha256sum split.json inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
