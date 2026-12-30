#!/bin/bash
#SBATCH --job-name=rar-g451-scale
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_scale_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_scale_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$1
rev=$2
[[ $out == "$base"/runs/g451_scale_[lq]_???????? && $rev =~ ^[0-9a-f]{40}$ ]]
cd "$out"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_scale.sbatch")
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c inputs.sha256 parents.sha256
read -r model ranks mem pack id ref <run.txt
test "$SLURM_NTASKS" = "$ranks"
test "$SLURM_MEM_PER_CPU" = "$mem"
prior=$base/runs/g451_extend_${model}_$id
copy=$base/analysis/g451_repack_$pack
(cd "$prior"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
(cd "$copy"; grep -Fxq "G451_REPACK_VERIFIED_${model}_$ranks" COMPLETE
 sha256sum --strict --status -c artifacts.sha256 parents.sha256 checkpoint.sha256)
cmp ramses_final3d "$prior/ramses_final3d"
cmp layout.json "$copy/layout.json"
for link in ic{8..12} ssp; do test "$link" -ef "$prior/$link"; done
for link in output_00003/{COMPLETE,data_00003.h5,info_00003.txt}; do
    test -L "$link"; test "$link" -ef "$copy/$link"
done
test "$(df -B1 --output=avail .|tail -1)" -gt 4294967296
cat policy.txt
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
source zoom_hydro_runtime.sh
export RAR_HDF5_PRESERVE_HILBERT=1
py(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
py g451_scale.py check
env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
scontrol show hostnames "$SLURM_JOB_NODELIST" >hosts.txt
printf '%s\n' "$SLURM_TASKS_PER_NODE" >placement.txt
TIMEFORMAT='%3R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
    --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } \
    >launcher.log 2>timing.txt
shopt -s nullglob
outputs=(output_*); backups=(backup_*); logs=(rank_*.log)
test "${outputs[*]}" = output_00003
test "${#backups[@]}" = 0
test "${#logs[@]}" = "$ranks"
grep -Fq 'Run completed' rank_0.log
for file in "${logs[@]}"; do
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' "$file"; then
        echo "Failed diagnostics in $file"; exit 1
    fi
done
sha256sum rank_*.log launcher.log >logs.sha256
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$copy"; sha256sum --strict --status -c checkpoint.sha256)
# Run the time series and restart checks independently. A failed check must
# still stop release, even if the other check has a usable timing result.
status=0
py g451_scale.py compare || status=1
py zoom_resume.py compare "$model" "$prior" output_00003/data_00003.h5 >overlap.json || status=1
test "$status" = 0
sha256sum job.sbatch revision.txt stage.sh claimed/jobid run.txt policy.txt effective.nml layout.json \
    runtime.txt hosts.txt placement.txt timing.txt baseline.json trial.json comparison.json overlap.json \
    logs.sha256 inputs.sha256 parents.sha256 >artifacts.sha256
echo "G451_SCALE_VERIFIED_${model}_$ranks" >COMPLETE
