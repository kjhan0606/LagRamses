#!/bin/bash
#SBATCH --job-name=rar-g451-regrid
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=02:30:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_regrid_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_regrid_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
prior=$base/runs/g451_extend_q_1804769
trial=$base/builds/peak_delta_build_1804913
rev=${1:?revision}
root=${2:?staged directory}
[[ $rev =~ ^[0-9a-f]{40}$ && $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/g451_regrid_[A-Za-z0-9]{8}$ ]]
[[ $SLURM_NTASKS == 16 && $SLURM_MEM_PER_CPU == 20480 && $SLURM_CPUS_PER_TASK == 1 ]]
cd "$root"
test "$PWD" = "$(pwd -P)"
cmp "$0" job.sbatch
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_regrid.sbatch")
grep -Fxq "$rev" revision.txt
mkdir claimed
trap 'echo "$LINENO" >"$root/FAILED"' ERR
echo "$SLURM_JOB_ID" >claimed/jobid
sha256sum --strict --status -c staged.sha256 donors.sha256
(cd "$prior"; grep -Fxq 'G451_EXTENDED_VERIFIED q' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 checkpoint.sha256 logs.sha256)
(cd "$trial"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
test "$(df -B1 --output=avail . | tail -1)" -gt 4294967296
cat policy.txt
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
py(){ env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
for arm in reference remap; do
    (
        cd "$arm"
        out=$PWD
        model=q
        for link in ssp ic{8..12} output_00003/{COMPLETE,info_00003.txt,data_00003.h5}; do
            test -e "$link" && test -L "$link" || exit 1
            test "$(realpath "$link")" = "$(realpath "$prior/$link")"
        done
        source "$root/zoom_hydro_runtime.sh"
        export RAR_HDF5_PRESERVE_HILBERT=1 RAR_QUMOND_GUESS_SAMPLE=1
        if [[ $arm == remap ]]; then
            export RAR_QUMOND_REGRID_GUESS=1 RAR_QUMOND_REGRID_SECANT=1 RAR_QUMOND_REGRID_GAS_HISTORY=1
        fi
        env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
        TIMEFORMAT='%3R'
        { time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
            --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } \
            >launcher.log 2>timing.txt
        shopt -s nullglob
        outputs=(output_*); backups=(backup_*); logs=(rank_*.log)
        test "${outputs[*]}" = output_00003
        test "${#backups[@]}" = 0
        test "${#logs[@]}" = 16
        grep -Fq 'Run completed' rank_0.log
        grep -Fq 'RAR_QUMOND_FFT_PRECOND_V1' rank_0.log
        for file in "${logs[@]}"; do
            if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|ERROR in solve_cooling' "$file"; then
                exit 1
            fi
        done
        py ../zoom_resume.py compare q "$prior" output_00003/data_00003.h5 >overlap.json
        sha256sum runtime.txt rank_*.log launcher.log timing.txt overlap.json >logs.sha256
        echo "$arm passed restart comparison"
    )
done
py g451_regrid.py >comparison.json
sha256sum --strict --status -c staged.sha256 donors.sha256
(cd "$prior"; sha256sum --strict --status -c checkpoint.sha256)
sha256sum claimed/jobid job.sbatch staged.sha256 policy.txt revision.txt comparison.json \
    {reference,remap}/{logs.sha256,effective.nml,runtime.txt,overlap.json,timing.txt} >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_REGRID_VERIFIED >COMPLETE
