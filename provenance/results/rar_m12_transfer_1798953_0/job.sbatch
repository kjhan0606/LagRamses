#!/bin/bash
#SBATCH --job-name=rar-m12-xfer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --array=0-1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_transfer_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_transfer_%A_%a.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_m12_transfer.sbatch)
out=$base/rar_m12_transfer_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read only processed FIRE profiles and imaging predictions. No particle or observational velocity reads. 1 GiB disk budget.' >policy.txt
show tools/rar_m12_transfer.py >task.py
d=$base/rar_fire_m12_1798940_$SLURM_ARRAY_TASK_ID
grep -Fxq FIRE_M12_VERIFIED "$d/COMPLETE"
grep -Fxq f5987f27a9dc94898353d339b6b09d1ac1a0e2a8 "$d/revision.txt"
cmp "$d/task.py" <(show tools/rar_fire_m12.py)
cmp "$d/job.sbatch" <(show tools/rar_fire_m12.sbatch)
(cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$d"/{host.json,enclosed.npz,cyl.npz} .
cp "$d/artifacts.sha256" parent.sha256
show results/rar_m12_target_1798947/target.npz >target.npz
show fire_ngc5105_plan_2026-12-21.md >plan.md
echo "$SLURM_ARRAY_TASK_ID" >index.txt
sha256sum task.py *.txt plan.md job.sbatch parent.sha256 *.npz host.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M12_NGC5105_VERIFIED progress.txt
sha256sum task.py *.txt plan.md job.sbatch inputs.sha256 parent.sha256 rings.csv comparison.csv >artifacts.sha256
echo M12_NGC5105_VERIFIED >COMPLETE
