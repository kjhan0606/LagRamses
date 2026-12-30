#!/bin/bash
#SBATCH --job-name=rar-q4-cost
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q4_cost_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q4_cost_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
audit=$base/analysis/g451_q4_check_$2
run=$base/runs/g451_q4_64_4ZTDvKPM
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_q4_cost.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
grep -Fxq G451_Q4_CHECKED_single64 "$audit/COMPLETE"
grep -Fxq 1897270 "$run/claimed/jobid"
test "$audit/64" -ef "$run"
for d in "$audit" "$run"; do
    (cd "$d"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
done
out=$base/analysis/g451_q4_cost_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum "$audit/artifacts.sha256" "$run/artifacts.sha256" >parents.sha256
cp "$base/analysis/g451_budget_1890312/budget.json" .
echo '196b943ebcf6463b6ee300b90ab60b88faf18b717940d947d5ce79d17cbae74f  budget.json' | sha256sum --strict --status -c -
cp "$audit"/{mode.txt,history64.json,original.json,check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
cp "$run"/summary.json .
(cd "$run"; grep '  output_00005/info_00005.txt$' raw.sha256 |sha256sum --strict --status -c -)
cp "$run"/output_00005/info_00005.txt info.txt
for f in g451_q4_cost g451_budget g451_rates g451_scale zoom_checkpoint_outlook;do show "$f.py" >"$f.py";done
date -Is >timestamp.txt
sacct -P -j 1804836,1804893,1804895,1897269,1897270,1897349,$2 \
    -o JobID,JobName,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,ReqMem,MaxRSS,NTasks,NodeList >slurm.psv
sha256sum job.sbatch revision.txt mode.txt timestamp.txt slurm.psv parents.sha256 *.py *.json info.txt >inputs.sha256
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_q4_cost.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt mode.txt timestamp.txt slurm.psv parents.sha256 inputs.sha256 estimate.json >artifacts.sha256
echo G451_Q4_COST_RECORDED >COMPLETE
