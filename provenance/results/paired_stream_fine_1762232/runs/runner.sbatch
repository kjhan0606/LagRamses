#!/bin/bash
#SBATCH --job-name=rar-wave-fine
#SBATCH --array=0-1%2
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_fine_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_fine_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_fine.sbatch")
root=${2:?stage}
digest=${3:?stage checksum}
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/paired_stream_fine_[0-9]+$ && $digest =~ ^[0-9a-f]{64}$ ]]
cd "$root"
echo "$digest  stage.sha256" |sha256sum -c --status
sha256sum -c --status stage.sha256 parents.sha256
test "$(cat revision.txt)" = "$rev"
built=$(cat build.txt)
grep -Fxq STREAM_FINE_READY COMPLETE
lev=7
ref=$base/runs/paired_fft128_1760865_9af5bb17
ic=$built/7
(cd "$ref";sha256sum --status -c stage.sha256 {qumond,newtonian}/{artifacts,raw}.sha256)
(cd "$built";grep -Fxq FFT128_BUILD_AND_IC_READY COMPLETE;sha256sum --status -c inputs.sha256 parents.sha256 fields.sha256)
leaves=$((4544*8**(lev-4)))
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4294967296
extract_code() {
    git -C "$repo" archive "$rev" -- provenance/tools/{paired_stream_pair,paired_dual_audit,paired_entropy,paired_fft_verify,paired_growth,paired_harmonics,paired_response,paired_step_inventory,paired_first_step,paired_sonic,paired_mesh_audit}.py tests/qumond_parent_force.py |tar xf - -C "$1"
}
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
mapfile -t cases < cases.txt
read -r method branch flux slope <<< "${cases[${SLURM_ARRAY_TASK_ID:?}]}"
for n in 2 68;do
name=$method/$branch/n$n
if [[ $n == 68 ]];then
    gate=$method/$branch/n2
    grep -Fxq STREAM_PAIR_VERIFIED "$gate/COMPLETE"
    sha256sum --status -c "$gate/artifacts.sha256" "$gate/raw.sha256" "$gate/inputs.sha256"
fi
for l in "$lev" "$((lev+1))";do
    test "$(realpath -e "$name/ic$l")" = "$ic/ic$l"
done
test -z "$(find "$name/run" -mindepth 1 ! -name effective.nml -print -quit)"
grep -Fxq " nstepmax=$n" "$name/run/effective.nml"
grep -Fxq " pressure_fix=.false." "$name/run/effective.nml"
grep -Fxq " slope_type=2" "$name/run/effective.nml"
grep -Fxq " riemann='hllc'" "$name/run/effective.nml"
mkdir "$name/execution"
trap 'if [[ ! -f "$name/COMPLETE" ]];then touch "$name/REVIEW_REQUIRED";fi' EXIT
cp "$0" "$name/job.sbatch"
echo "$rev" > "$name/revision.txt"
echo "job=$SLURM_JOB_ID path=$root/$name/run/effective.nml build=$built steps=$n runner=$rev free_bytes=$free" > "$name/launch.txt"
work=$root/$name/execution
extract_code "$work"
exe=$work/ramses_final3d
cp "$built/source/bin/ramses_final3d" "$exe"
cmp "$exe" "$built/source/bin/ramses_final3d"
sha256sum stage.sha256 "$name"/{job.sbatch,launch.txt,revision.txt,execution/ramses_final3d,execution/provenance/tools/*.py,execution/tests/*.py} > "$name/inputs.sha256"
export RAR_SLOPE_COUNTS=1 RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_EVOLVE_DT=0.02 RAR_QUMOND_FFT_PRECOND=1
log=$name/run/run.log
(cd "$name/run";srun --input=none --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml </dev/null >run.log 2>&1)
test -z "$(find "$name/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
if grep -Fq 'MUSCL: minmod with sound speed velocity slope limit' "$log";then exit 1;fi
grep -Fq 'Run completed' "$log"
if grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' "$log";then exit 1;fi
test "$(stat -c%s "$name/run/entropy.bin")" = "$((2*leaves*5*8))"
test "$(stat -c%s "$name/run/gas_base.bin")" = "$(((n+1)*4105*8))"
sha256sum --status -c "$name/inputs.sha256" stage.sha256 parents.sha256
sha256sum "$name"/{inputs.sha256,run/*} > "$name/raw.sha256"
(unset LD_LIBRARY_PATH
export PYTHONPATH="$work/tests"
/home/kjhan/miniconda3/bin/python -B "$work/provenance/tools/paired_stream_pair.py" "$root/$name" "$ref" "$branch" "$n" "$lev" > "$name/audit.json")
test -s "$name/audit.json"
if ((n==68));then test -s "$name/density.npz";fi
sha256sum --status -c "$name/raw.sha256" "$name/inputs.sha256"
shopt -s nullglob
sha256sum "$name"/{raw.sha256,audit.json,*.npz} > "$name/artifacts.sha256"
echo STREAM_PAIR_VERIFIED > "$name/COMPLETE"

done
