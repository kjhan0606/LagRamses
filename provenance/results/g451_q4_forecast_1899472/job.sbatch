#!/bin/bash
#SBATCH --job-name=rar-g451-q4-forecast
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q4_forecast_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q4_forecast_%j.err
# Forecast from existing measurements only. Do not change the production queue.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
id=$2
[[ $id =~ ^[0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_q4_forecast.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
audit=$base/analysis/g451_q4_check_$id
old=$base/analysis/g451_q4_cost_1897404
out=$base/analysis/g451_q4_forecast_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
grep -Fxq G451_Q4_CHECKED_paired "$audit/COMPLETE"
grep -Fxq G451_Q4_COST_RECORDED "$old/COMPLETE"
echo "a2fb38923d45833e2de452f8d113db75e417acb3298a501ddf70afe9b57d7ec6  $old/artifacts.sha256" >parents.sha256
sha256sum "$audit/artifacts.sha256" >>parents.sha256
for d in "$audit" "$old";do
    (cd "$d";test ! -e FAILED;sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
done
cp "$old"/{estimate.json,reconstruction.json,budget.json} .
cp "$audit"/{history16.json,history64.json,cells.json,history.json,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
for n in 16 64;do
    d=$(readlink -f "$audit/$n")
    [[ $d == "$base"/runs/g451_q4_${n}_???????? ]]
    (cd "$d";grep -Fxq "G451_Q4_MEASURED_$n" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    cp "$d/summary.json" "summary$n.json"
    sha256sum "$d/artifacts.sha256" >>parents.sha256
done
sha256sum --strict --status -c parents.sha256
for t in g451_q4_forecast g451_rates g451_scale zoom_checkpoint_outlook;do show "$t.py" >"$t.py";done
date -Is >timestamp.txt
sacct -P --units=K -j "1804836,1804893,1804895,1897269,1897270,$id" \
    -o JobID,JobName,State,ExitCode,Submit,Start,End,ElapsedRaw,AllocCPUS,ReqMem,MaxRSS,NTasks,NodeList >slurm.psv
sha256sum job.sbatch revision.txt timestamp.txt slurm.psv parents.sha256 *.py *.json >inputs.sha256
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB g451_q4_forecast.py
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt timestamp.txt slurm.psv inputs.sha256 parents.sha256 forecast.json >artifacts.sha256
echo G451_Q4_FORECAST_VERIFIED >COMPLETE
