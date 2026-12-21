#!/bin/bash
#SBATCH --job-name=rar-r2-flow-plot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_flow_plot_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_flow_plot_%j.err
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
cmp "$0" <(show tools/peak_r2_flow_plot.sbatch)
out=$base/analysis/peak_r2_flow_plot_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Early gas velocities, two locations, no evolution, snapshots or backups. 512 MiB allowance.' >policy.txt
export MPLCONFIGDIR="$out/mpl"
show tools/peak_r2_flow_plot.py >task.py
show peak_r2_response_plan_2026-12-21.md >plan.md
show results/peak_qpp_response_1799782/summary.json >compact.json
ln -s "$base/analysis/peak_r2_response_1799776" wide
(cd wide
 test ! -e FAILED
 grep -Fxq R2_RESPONSE_MEASURED COMPLETE
 grep -Fxq 67e83340f68d524956e78fd92e7c7d887d07cd78 revision.txt
 cmp job.sbatch <(show tools/peak_r2_response.sbatch)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp wide/summary.json wide.json
sha256sum job.sbatch revision.txt policy.txt plan.md task.py compact.json wide.json wide/artifacts.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json velocities.pdf velocities.png >artifacts.sha256
echo R2_FLOW_PLOT_VERIFIED >COMPLETE
