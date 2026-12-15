#!/bin/bash
#SBATCH --job-name=rar-sonic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_sonic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_sonic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_sonic.sbatch")
root=$base/runs/paired_sonic_from_1757995
built=$base/builds/paired_sonic_1758169
stage=ff00310bcdc4ae0916e53eb591c8460059dfde80dc4b8a2defb3065cd9ccefc6
(cd "$built"
 grep -Fxq SONIC_BUILD_TESTS_PASSED COMPLETE
 echo "fff6510d1cbf22764a620d2156a4866fe39eec99220a9eb6e69d00eb77a374af  inputs.sha256"|sha256sum --status -c
 sha256sum --status -c inputs.sha256
 grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90)
git -C "$repo" diff --quiet "$(cat "$built/revision.txt")" "$rev" -- . ':(exclude)provenance'
parent=$base/analysis/qumond_parent_spectra_1757442
cd "$root"
check() {
    echo "$stage  stage.sha256"|sha256sum --status -c
    sha256sum --status -c stage.sha256
    (cd "$parent";sha256sum --status -c "$root/paired_inputs.sha256")
}
check
mapfile -t configs < <(tail -n +2 cases.txt)
for row in "${configs[@]}";do
    read -r name template br n dt slope <<< "$row"
    ic=qumond
    if [[ $br == lcdm ]];then ic=lcdm;fi
    for lev in ic4 ic5;do
        test "$(realpath -e "$name/$lev")" = "$parent/paired/$ic/$lev"
    done
    test -z "$(find "$name/run" -mindepth 1 ! -name effective.nml -print -quit)"
done
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
mkdir execution
trap 'if [[ ! -f COMPLETE ]]; then touch REVIEW_REQUIRED;fi' EXIT
cp "$0" job.sbatch
echo "job=$SLURM_JOB_ID build=1758169 runner=$rev free_bytes=$free" > launch.txt
echo "$rev" > revision.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
cp "$built/source/bin/ramses_final3d" execution/
exe=$root/execution/ramses_final3d
cmp "$exe" "$built/source/bin/ramses_final3d"
cp "$built/inputs.sha256" execution/build.sha256
sha256sum stage.sha256 job.sbatch launch.txt revision.txt execution/* > inputs.sha256
for key in ${!RAR_@};do unset "$key";done
export RAR_SLOPE_COUNTS=1 RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
failed=0
mapfile -t configs < <(tail -n +2 cases.txt)
for row in "${configs[@]}";do
    read -r name template br n dt slope <<< "$row"
    check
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
        echo "$name NO_SLOPE_MARKER $status" >> status.txt
        failed=1
        continue
    fi
    if [[ $status != 0 ]] || ! grep -Fq 'Run completed' "$log" || \
       grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' "$log" || \
       [[ $(stat -c%s "$name/run/entropy.bin") != $((2*4544*5*8)) ]] || \
       [[ $(stat -c%s "$name/run/gas_base.bin") != $(((n+1)*4105*8)) ]];then
        echo "$name REVIEW $status" >> status.txt
        failed=1
        continue
    fi
    if [[ $br == lcdm ]];then
        grep -Fq 'FFT direct solve DONE' "$log"
    fi
    echo "$name DONE" >> status.txt
done
check
sha256sum --status -c inputs.sha256
shopt -s nullglob
sha256sum inputs.sha256 status.txt */run/{run.log,gas_base.bin,entropy.bin} */run/paired_force_*.tsv > raw.sha256
test "$failed" = 0
echo SONIC_RUNS_FINISHED_REQUIRES_ANALYSIS > COMPLETE
