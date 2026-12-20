#!/bin/bash
#SBATCH --job-name=rar-ddo-predict
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_edge_predict_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_edge_predict_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_edge_predict.sbatch)
out=$base/analysis/ddo154_edge_predict_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Compare frozen DDO 154 models with the published Iorio table. No snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/ddo154_edge_predict.py >task.py
d=ddo154_edge_score_1799042
for f in metrics.csv residuals.csv;do
    show results/$d/$f >"$f"
    show results/$d/artifacts.sha256|awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
done
sha256sum job.sbatch revision.txt task.py policy.txt metrics.csv residuals.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 policy.txt summary.json tests.csv predictions.csv >artifacts.sha256
echo DDO154_EDGE_PREDICT_VERIFIED >COMPLETE
