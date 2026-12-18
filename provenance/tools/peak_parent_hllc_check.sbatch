#!/bin/bash
#SBATCH --job-name=rar-hllc-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_hllc_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_hllc_check_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_hllc_check.sbatch")
src=$base/runs/peak_parent_hllc_gate_b1773640
ref=$base/runs/peak_parent_qstep_1772901
(cd "$src"; grep -Fxq 1773645 jobid.txt; sha256sum --strict --status -c inputs.sha256; test -z "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)")
out=$base/analysis/peak_parent_hllc_check_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src"/{rank_*.log,check.py,timing.txt,effective.nml} .
cp -r "$src"/{provenance,tests} .
cp "$ref/summary.json" reference.json
sha256sum job.sbatch revision.txt rank_*.log tests/*.py provenance/tools/*.py check.py reference.json "$src/inputs.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_qumond_parent_target.py gate rank_0.log > summary.json
/home/kjhan/miniconda3/bin/python -sB check.py reference.json > stages.json
sha256sum -c --strict --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json stages.json reference.json timing.txt effective.nml > artifacts.sha256
echo HLLC_STAGE_LOGS_VERIFIED > COMPLETE
