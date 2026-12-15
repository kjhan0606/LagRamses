#!/bin/bash
#SBATCH --job-name=rar-grid64
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=0-2%3
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_grid64_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_grid64_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_grid64.sbatch")
root=$base/runs/paired_grid64_from_1758659
built=$base/builds/paired_grid64_1758659
cd "$root"
check() {
    echo '768b0836cbc5f00f15abff894d1b5a4bcf5ea502b75b8dd14a8bd3813df368a2  stage.sha256'|sha256sum --status -c
    sha256sum --status -c stage.sha256
    (cd "$built"; sha256sum --status -c "$root/inputs.sha256" "$root/paired_inputs.sha256")
}
check
git -C "$repo" diff --quiet "$(cat "$built/revision.txt")" "$rev" -- . ':(exclude)provenance'
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$built/source/patch/lagRamses/amr_step.jaehyun.f90"
mapfile -t configs < <(tail -n +2 cases.txt)
read -r name br n dt slope <<< "${configs[${SLURM_ARRAY_TASK_ID:?}]}"
ic=qumond
if [[ $br == lcdm ]];then ic=lcdm;fi
for lev in ic6 ic7;do
    test "$(realpath -e "$name/$lev")" = "$built/paired/$ic/$lev"
done
test -z "$(find "$name/run" -mindepth 1 ! -name effective.nml -print -quit)"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 1073741824
mkdir "$name/execution"
trap 'if [[ ! -f "$name/COMPLETE" ]]; then touch "$name/REVIEW_REQUIRED";fi' EXIT
cp "$0" "$name/job.sbatch"
echo "array=$SLURM_ARRAY_JOB_ID case=$name job=$SLURM_JOB_ID build=1758659 runner=$rev free_bytes=$free" > "$name/launch.txt"
echo "$rev" > "$name/revision.txt"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
cp "$built/source/bin/ramses_final3d" "$name/execution/"
exe=$root/$name/execution/ramses_final3d
cmp "$exe" "$built/source/bin/ramses_final3d"
sha256sum stage.sha256 "$name"/{job.sbatch,launch.txt,revision.txt,execution/*} > "$name/inputs.sha256"
for key in ${!RAR_@};do unset "$key";done
export RAR_SLOPE_COUNTS=1 RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
failed=0
if [[ $br != lcdm ]];then
    export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
    export RAR_QUMOND_EVOLVE_DT="$dt"
else
    unset RAR_QUMOND_STAGE_HISTORY RAR_QUMOND_COMPOSITE_PUBLISH RAR_QUMOND_COMPOSITE_EVOLVE RAR_QUMOND_EVOLVE_DT
fi
log=$name/run/run.log
status=0
(cd "$name/run" && srun --input=none --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml </dev/null >run.log 2>&1) || status=$?
test -z "$(find "$name/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
if [[ $slope == 9 ]] && ! grep -Fq 'MUSCL: minmod with sound speed velocity slope limit' "$log";then
    failed=1
fi
if [[ $status != 0 ]] || ! grep -Fq 'Run completed' "$log" || \
   grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' "$log" || \
   [[ $(stat -c%s "$name/run/entropy.bin") != $((2*290816*5*8)) ]] || \
   [[ $(stat -c%s "$name/run/gas_base.bin") != $(((n+1)*4105*8)) ]];then
    failed=1
fi
if [[ $br == lcdm ]] && ! grep -Fq 'FFT direct solve DONE' "$log";then failed=1;fi
if [[ $failed == 0 ]];then
    echo "$name DONE" > "$name/status.txt"
else
    echo "$name REVIEW $status" > "$name/status.txt"
fi
check
sha256sum --status -c "$name/inputs.sha256"
shopt -s nullglob
sha256sum "$name"/{inputs.sha256,status.txt,run/*} > "$name/raw.sha256"
test "$failed" = 0
echo GRID64_RUN_FINISHED_REQUIRES_ANALYSIS > "$name/COMPLETE"
