#!/bin/bash
#SBATCH --job-name=rar-dense-gas
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=0-5%6
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_dense_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_dense_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_dense.sbatch")
case ${2:-1759177} in
   1759177) root=$base/runs/paired_dense_1759177
            digest=96d961c2c649d2e497e36e92a8281bc9f41d6b307363b64cbb0fb0d3f8eb4ef4 ;;
   *) [[ "$2" =~ ^[0-9]+$ && "$3" =~ ^[a-f0-9]{64}$ ]]
      root=$base/runs/paired_dense_$2
      digest=$3
      grep -Fq '"cutoff": 15' "$root/sphere.txt"
      ((SLURM_ARRAY_TASK_ID>=2 && SLURM_ARRAY_TASK_ID<=5));;
esac
cd "$root"
check() {
    grep -Fxq DENSE_INPUTS_ONLY COMPLETE
    echo "$digest  stage.sha256" | sha256sum --status -c
    sha256sum --status -c stage.sha256 fields.sha256 builds.sha256
}
check
id=${SLURM_ARRAY_TASK_ID:?}
lev=$((4+id/2))
name=$lev/newtonian
if ((id%2));then name=$lev/qumond;fi
built=$(cat "$lev/build.txt")
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$built/source/patch/lagRamses/amr_step.jaehyun.f90"
for l in "$lev" "$((lev+1))";do
    test "$(realpath -e "$name/ic$l")" = "$root/$lev/ic$l"
done
leaves=$((4544*8**(lev-4)))
n=68
slope=9
dt=0.02
br=${name#*/}
test -z "$(find "$name/run" -mindepth 1 ! -name effective.nml -print -quit)"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
mkdir "$name/execution"
trap 'if [[ ! -f "$name/COMPLETE" ]]; then touch "$name/REVIEW_REQUIRED";fi' EXIT
cp "$0" "$name/job.sbatch"
echo "array=$SLURM_ARRAY_JOB_ID case=$name job=$SLURM_JOB_ID build=$built runner=$rev free_bytes=$free" > "$name/launch.txt"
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
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_EVOLVE_DT="$dt"
log=$name/run/run.log
status=0
(cd "$name/run" && srun --input=none --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml </dev/null >run.log 2>&1) || status=$?
test -z "$(find "$name/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
if [[ $slope == 9 ]] && ! grep -Fq 'MUSCL: minmod with sound speed velocity slope limit' "$log";then
    failed=1
fi
if [[ $status != 0 ]] || ! grep -Fq 'Run completed' "$log" || \
   grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' "$log" || \
   [[ $(stat -c%s "$name/run/entropy.bin") != $((2*leaves*5*8)) ]] || \
   [[ $(stat -c%s "$name/run/gas_base.bin") != $(((n+1)*4105*8)) ]];then
    failed=1
fi
if [[ $(grep -c RAR_QUMOND_EVOLVE_END_V1 "$log") != 68 ]];then failed=1;fi
if [[ $(grep -c RAR_QUMOND_PUBLICATION_V1 "$log") != 69 ]];then failed=1;fi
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
echo DENSE_RUN_REQUIRES_ANALYSIS > "$name/COMPLETE"
