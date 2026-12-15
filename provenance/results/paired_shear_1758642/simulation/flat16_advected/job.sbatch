#!/bin/bash
#SBATCH --job-name=rar-shear
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --array=0-3%2
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_shear_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_shear_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_shear.sbatch")
root=$base/runs/paired_shear_1758590
built=$base/builds/paired_shear_1758589
methods=(min hllc limit flat)
want=${methods[${SLURM_ARRAY_TASK_ID:?}]}
cd "$root"
check() {
    echo '0e31dd40f72cb6d0aed85848535b3fb635b8e745097ceff446cf4d3c0c36d8bd  stage.sha256'|sha256sum --status -c
    sha256sum --status -c stage.sha256 fields.sha256
    (cd "$built"
     grep -Fxq SHEAR_BUILD_READY COMPLETE
     echo 'dd3b743d6db1b77d308cd48a56fe17d8d108e4794ac5588548741ecbaeabc201  inputs.sha256' |sha256sum --status -c
     sha256sum --status -c inputs.sha256)
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$built/source/patch/lagRamses/amr_step.jaehyun.f90"
}
check
cmp revision.txt "$built/revision.txt"
git -C "$repo" diff --quiet "$(cat "$built/revision.txt")" "$rev" -- . ':(exclude)provenance'
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 805306368
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
failures=0
count=0
mapfile -t configs < <(tail -n +2 cases.txt)
for row in "${configs[@]}";do
    read -r name lev shape method solver slope <<< "$row"
    if [[ $method != "$want" ]];then continue;fi
    count=$((count+1))
    for l in "$lev" "$((lev+1))";do
        test "$(realpath -e "$name/ic$l")" = "$root/fields/$((2**lev))/$shape/ic$l"
    done
    test -z "$(find "$name/run" -mindepth 1 ! -name effective.nml -print -quit)"
    mkdir "$name/execution"
    cp "$0" "$name/job.sbatch"
    echo "array=$SLURM_ARRAY_JOB_ID case=$name job=$SLURM_JOB_ID build=$built runner=$rev free_bytes=$free" > "$name/launch.txt"
    echo "$rev" > "$name/revision.txt"
    cp "$built/source/bin/ramses_final3d" "$name/execution/"
    exe=$root/$name/execution/ramses_final3d
    cmp "$exe" "$built/source/bin/ramses_final3d"
    sha256sum stage.sha256 "$name"/{job.sbatch,launch.txt,revision.txt,execution/*} > "$name/inputs.sha256"
    for key in ${!RAR_@};do unset "$key";done
    export RAR_SLOPE_COUNTS=1 RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
    failed=0
    log=$name/run/run.log
    status=0
    (cd "$name/run" && srun --input=none --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml </dev/null >run.log 2>&1) || status=$?
    test -z "$(find "$name/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
    if [[ $status != 0 ]] || ! grep -Fq 'Run completed' "$log" || \
       grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' "$log" || \
       [[ $(stat -c%s "$name/run/entropy.bin") != $((2*4544*8**(lev-4)*8*8)) ]] || \
       [[ $(stat -c%s "$name/run/gas_base.bin") != $((29*4105*8)) ]];then
        failed=1
    fi
    if ! grep -Fq 'RAR_SHEAR_ZERO' "$log";then failed=1;fi
    if [[ $failed == 0 ]];then
        echo "$name DONE" > "$name/status.txt"
    else
        echo "$name REVIEW $status" > "$name/status.txt"
    fi
    check
    sha256sum --status -c "$name/inputs.sha256"
    shopt -s nullglob
    sha256sum "$name"/{inputs.sha256,status.txt,run/*} > "$name/raw.sha256"
    cat "$name/status.txt"
    if [[ $failed == 0 ]];then
        echo SHEAR_RUN_FINISHED_REQUIRES_ANALYSIS > "$name/COMPLETE"
    else
        touch "$name/REVIEW_REQUIRED"
        failures=$((failures+1))
    fi
done
test "$count" = 6
test "$failures" = 0
