#!/bin/bash
#SBATCH --job-name=rar-g451-llf128
#SBATCH --partition=normal
#SBATCH --ntasks=128
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=00:25:00
#SBATCH --nice=10000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_llf128_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_llf128_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
model=l
out=$1
rev=$2
[[ $out == "$base"/runs/g451_llf128_???????? && $rev =~ ^[a-f0-9]{40}$ ]]
[[ $SLURM_NTASKS == 128 && $SLURM_MEM_PER_CPU == 8192 ]]
grep -Fq '/home/kjhan/BackUP/rar' "$base/project_identity.json"
cd "$out"
test "$(pwd -P)" = "$out"
cmp "$0" job.sbatch
for file in job.sbatch measure.py effective.nml reference.sha256; do
    cmp "$file" <(git -C "$repo" show "$rev:provenance/results/g451_llf128_z39/$file")
done
mkdir claimed
echo "$SLURM_JOB_ID" >claimed/id
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
src=$base/runs/g451_z29_l_1923828
prior=$base/runs/g451_z39_l_1913267
grep -Fxq 'G451_Z39_VERIFIED l' "$prior/COMPLETE"
echo "35fb1c6555917cee1d7b1584056a6970b20be020b00d3cf0bf37768abaa505b1  $prior/checkpoint.sha256" >parents.sha256
echo "23d1cb3b6678e164c79bffdf4ee52c5dc2a2e9dd10cfcba7b261c41fbee74a59  $src/inputs.sha256" >>parents.sha256
sha256sum --strict --quiet -c parents.sha256
(cd "$prior";sha256sum --strict --quiet -c artifacts.sha256 checkpoint.sha256)
(cd "$src";sha256sum --strict --quiet -c inputs.sha256)
test "$(df -PB1 . |awk 'END{print $4}')" -gt 2147483648
sha256sum --strict --quiet -c staged.sha256
sha256sum --strict --quiet -c reference.sha256 <reference.log
cmp effective.nml <(sed -e 's/^  nstepmax=1532$/  nstepmax=1026/' -e 's/^  aout=0.033333333333333333$/  aout=1.1/' "$src/effective.nml")
cp "$src"/{ramses_final3d,zoom_hydro_runtime.sh} .
for link in ssp ic8 ic9 ic10 ic11 ic12;do ln -s "$prior/$link" "$link";done
mkdir output_00005
for name in COMPLETE data_00005.h5 info_00005.txt;do ln -s "$prior/output_00005/$name" output_00005/;done
grep -E '  (ssp/|zoom_hydro_runtime.sh|ramses_final3d)' "$src/inputs.sha256" >resources.sha256
sha256sum --strict --quiet -c resources.sha256
sha256sum --strict --quiet -c "$prior/checkpoint.sha256"
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB measure.py --test >tests.txt
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=0
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
test "$(find . -maxdepth 1 \( -name 'output_*' -o -name 'backup*' \) -print)" = ./output_00005
logs=(rank_*.log)
test "${#logs[@]}" = 128
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' launcher.log rank_*.log;then echo diagnostics >FAILED;exit 1;fi
sha256sum launcher.log rank_*.log >logs.sha256
env -u LD_LIBRARY_PATH "$py" -IsB measure.py >comparison.json
sha256sum --strict --quiet -c staged.sha256 resources.sha256 parents.sha256
sha256sum revision.txt staged.sha256 parents.sha256 resources.sha256 logs.sha256 tests.txt comparison.json >artifacts.sha256
echo G451_LLF128_TIMING_VERIFIED >COMPLETE
