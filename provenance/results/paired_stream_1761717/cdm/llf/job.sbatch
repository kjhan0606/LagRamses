#!/bin/bash
#SBATCH --job-name=rar-wave-cdm
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --array=0-2%3
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_cdm_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_cdm_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_cdm.sbatch")
root=$base/runs/paired_stream_cdm_${rev:0:12}
digest=${2:?staging digest}
diag=$base/runs/lcdm_grid64_links_1759279
icdir=$base/builds/paired_grid64_1758659
cd "$root"
mapfile -t cases < cases.txt
read -r name label mode beta <<< "${cases[${SLURM_ARRAY_TASK_ID:?}]}"
old=$base/runs/paired_dual_mass_1760088/${label}64
check(){
    echo "$digest  stage.sha256"|sha256sum --status -c
    sha256sum --status -c stage.sha256 parents.sha256
    grep -Fxq "$rev" revision.txt
    (cd "$icdir";sha256sum --status -c paired_inputs.sha256)
    (cd "$old/..";sha256sum --status -c "${label}64/raw.sha256")
    (cd "$diag";sha256sum --status -c inputs.sha256 raw.sha256)
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$diag/source/patch/lagRamses/amr_step.jaehyun.f90"
}
check
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 536870912
mkdir "$name/execution"
trap 'touch "$root/$name/FAILED"' ERR
cp "$0" "$name/job.sbatch"
exe="$root/$name/execution/ramses_final3d"
cp "$diag/execution/ramses_final3d" "$exe"
cmp "$exe" "$old/execution/ramses_final3d"
sha256sum "$exe" "$name/job.sbatch" stage.sha256 > "$name/inputs.sha256"
git -C "$repo" archive "$rev" -- 'provenance/tools/paired*.py' tests/qumond_cosmo_step.nml.in tests/check_qumond_cosmo_step.py |tar -C "$name/execution" -xf -
tools=$root/$name/execution/provenance/tools
src=$base/runs/paired_growth_from_1757679/source
test "$(git -C "$src" rev-parse HEAD)" = 6dd3c97d8c6e8968511cfdc2de51c57814d5fd63
sha256sum "$tools"/*.py "$name/execution/tests"/* >> "$name/inputs.sha256"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
export RAR_SLOPE_COUNTS=1 RAR_GLOBAL_INVENTORY=1 RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
for n in 2 60;do
    here=$root/$name/n$n
    check
    sha256sum --status -c "$name/inputs.sha256"
    if [[ $n == 60 ]];then grep -Fxq VERIFIED "$name/n2/COMPLETE";fi
    for ic in ic6 ic7;do test "$(realpath -e "$here/$ic")" = "$icdir/paired/lcdm/$ic";done
    test -z "$(find "$here/run" -mindepth 1 ! -name effective.nml -print -quit)"
    echo "$SLURM_ARRAY_JOB_ID $SLURM_JOB_ID $here/run/effective.nml $name $rev" |tee "$here/launch.txt"
    (cd "$here/run" && srun --input=none --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml </dev/null >run.log 2>&1)
    log=$here/run/run.log
    test -z "$(find "$here/run" \( -name '*.h5' -o -name 'output_*' -o -name 'backup_*' \) -print -quit)"
    grep -Fq 'Run completed' "$log"
    grep -Fq 'FFTW3 CPU direct Poisson solver enabled' "$log"
    grep -Fq 'FFT direct solve DONE' "$log"
    if grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' "$log";then false;fi
    grep '^ *RAR_CDM_EXACT_V2 ' "$log" > "$here/exact.txt"
    test "$(wc -l < "$here/exact.txt")" = "$((2*n+1))"
    (unset LD_LIBRARY_PATH
     export PYTHONPATH="$tools:$root/$name/execution/tests:$src/provenance/tools:$src/tests"
     /home/kjhan/miniconda3/bin/python -B "$tools/paired_interp.py" "$here" "$old" "$n" > "$here/audit.json")
    (cd "$here";sha256sum run/* launch.txt exact.txt audit.json > artifacts.sha256
     if test "$n" = 60;then sha256sum endpoint.npz >> artifacts.sha256;fi
     sha256sum --status -c artifacts.sha256)
    echo VERIFIED > "$here/COMPLETE"
done
check
sha256sum --status -c "$name/inputs.sha256"
sha256sum "$name"/{inputs.sha256,n*/artifacts.sha256,n*/COMPLETE} > "$name/outputs.sha256"
echo STREAM_CDM_VERIFIED > "$name/COMPLETE"
