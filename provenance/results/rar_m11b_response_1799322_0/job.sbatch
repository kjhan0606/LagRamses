#!/bin/bash
#SBATCH --job-name=rar-m11b-response
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --array=0-1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_response_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m11b_response_%A_%a.err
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
cmp "$0" <(show tools/rar_m11b_response.sbatch)
out=$base/rar_m11b_response_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_m11b_response.py >task.py
src=$base/rar_fire_expand_1797057
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_fire_expand_1797057/$h.sha256);done
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq NATIVE_APERTURES_VERIFIED "$src/COMPLETE"
ln -s "$src"/m11b_native.npz .
ref=$base/rar_fire_fieldcheck_1797011
for h in inputs artifacts;do cmp "$ref/$h.sha256" <(show results/rar_fire_fieldcheck_1797011/$h.sha256);done
(cd "$ref";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq NATIVE_SOLVER_VERIFIED "$ref/COMPLETE"
show tools/rar_fire_nativefield.py >native.py
cmp native.py "$ref/native.py"
cp "$ref"/{reference.py,stencil.py} .
show results/rar_fire_roots_1797229/roots.csv >roots.csv
show fire_gas_response_plan_2026-12-21.md >plan.md
cases=(fine wide)
echo "${cases[SLURM_ARRAY_TASK_ID]}" >case.txt
sha256sum *.py *.csv *.npz *.txt plan.md job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$(cat case.txt)" >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq GAS_RESPONSE_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt case.txt checks.csv profiles.csv annuli.csv >artifacts.sha256
echo GAS_RESPONSE_VERIFIED >COMPLETE
