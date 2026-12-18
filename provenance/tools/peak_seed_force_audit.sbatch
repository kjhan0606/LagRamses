#!/bin/bash
#SBATCH --job-name=rar-seed-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_force_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_force_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_seed_force_audit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_seed_force_audit.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/runs/peak_dual_series_1776625" q
ln -s "$base/runs/peak_zoom_lepoch_1776871" l
git -C "$repo" show "$1:provenance/tools/peak_seed_force_audit.py" > audit.py
src=provenance/results/peak_initial_force_1779165
git -C "$repo" show "$1:$src/summary.json" > reference.json
git -C "$repo" show "$1:$src/inputs.sha256" | grep '  [ql]/ic14/ic_deltab$' > inputs.sha256
test "$(wc -l < inputs.sha256)" = 2
sha256sum audit.py reference.json >> inputs.sha256
sha256sum --strict --status -c inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB audit.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo SEED_FORCE_AUDITED > COMPLETE
