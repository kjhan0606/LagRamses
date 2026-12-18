#!/bin/bash
#SBATCH --job-name=rar-astra-live-a
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_amr_live_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_amr_live_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_amr_live_audit.sbatch")
src=$base/runs/astra_amr_live_run_1780700
out=$base/analysis/astra_amr_live_audit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$src";sha256sum --strict --status -c inputs.sha256)
test -z "$(find "$src" -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
test "$(du -sb "$src"|cut -f1)" -lt 8589934592
cp "$src"/{live.???,summary.json,base_summary.json,tree_summary.json,run.log,inputs.sha256,output_policy.txt,effective.nml} .
grep -Fq 'Run completed' run.log
if grep -Eiq 'failed to converge|NaN/Inf detected|MPI_ABORT|ERROR:|FATAL:' run.log; then exit 1; fi
git -C "$repo" show "$rev:provenance/tools/astra_amr_live_verify.py" > verify.py
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB verify.py > audit.json
sha256sum job.sbatch revision.txt verify.py inputs.sha256 effective.nml output_policy.txt run.log summary.json audit.json live.??? tree_summary.json base_summary.json > artifacts.sha256
echo ASTRA_LIVE_AUDIT_VERIFIED > COMPLETE
