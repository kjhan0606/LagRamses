#!/bin/bash
#SBATCH --job-name=rar-r2-heat
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_heat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_heat_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_r2_heat.sbatch)
out=$base/analysis/peak_r2_heat_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_r2_heat_plan_2026-12-21.md >plan.md
echo "Two pairs of existing cooling logs. No evolution, snapshots or backups. 512 MiB allowance." >policy.txt
show tools/peak_r2_heat.py >task.py
for name in check_qumond_cosmo_step check_grafic_zoom_reader;do
    git -C "$repo" show "$rev:tests/$name.py" >"$name.py"
done
mkdir compact wide
ln -s "$base/runs/peak_qpp_first_q_1790427" compact/q
ln -s "$base/runs/peak_qpp_first_l_1790426" compact/l
ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_r2_first_q_rAVryROG wide/q
ln -s /gpfs/kjhan/RAR_QUMOND/runs/peak_r2_first_l_z563P2xL wide/l
verify(){
    local key=$1 src=$2 label=$3
    cmp "$key/artifacts.sha256" <(show results/"$src"/artifacts.sha256)
    (cd "$key";test ! -e FAILED;grep -Fxq "$label ${key##*/}" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 logs.sha256)
}
verify compact/q peak_qpp_first_q_1790427 QPP_STEP_VERIFIED
verify compact/l peak_qpp_first_l_1790426 QPP_STEP_VERIFIED
verify wide/q peak_r2_first_q_1799630 R2_STEP_VERIFIED
verify wide/l peak_r2_first_l_1799631 R2_STEP_VERIFIED
sha256sum job.sbatch revision.txt plan.md policy.txt *.py {compact,wide}/{q,l}/{artifacts,logs}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json >artifacts.sha256
echo R2_COOLING_MEASURED >COMPLETE
