#!/bin/bash
#SBATCH --job-name=rar-fire-equalforce
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_equalforce_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_equalforce_%j.err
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
cmp "$0" <(show tools/rar_fire_equalforce.sbatch)
out=$base/rar_fire_equalforce_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_equalforce.py >task.py
src=$base/rar_fire_expand_1797057
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_fire_expand_1797057/$h.sha256);done
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq NATIVE_APERTURES_VERIFIED "$src/COMPLETE"
ln -s "$src"/m11b_native.npz .
src=$base/rar_fire_shell_1797148
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_fire_shell_1797148/$h.sha256);done
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq FIRE_SHELL_VERIFIED "$src/COMPLETE"
ln -s "$src"/shell.npz .
ref=$base/rar_fire_fieldcheck_1797011
for h in inputs artifacts;do cmp "$ref/$h.sha256" <(show results/rar_fire_fieldcheck_1797011/$h.sha256);done
(cd "$ref";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq NATIVE_SOLVER_VERIFIED "$ref/COMPLETE"
show tools/rar_fire_nativefield.py >native.py
cmp native.py "$ref/native.py"
cp "$ref"/{reference.py,stencil.py} .
show results/rar_fire_shell_1797148/masses.csv >masses.csv
show results/rar_fire_outer_1797157/forces.csv >forces.csv
show results/rar_fire_extended_1797098/extended.csv >extended.csv
echo "$2" >case.txt
sha256sum *.py *.npz *.csv case.txt revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$2" >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_EQUALFORCE_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt case.txt curves.csv shells.csv >artifacts.sha256
echo FIRE_EQUALFORCE_VERIFIED >COMPLETE
