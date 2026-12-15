#!/bin/bash
#SBATCH --job-name=rar-dual-mass
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=0-1%2
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_dual_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_dual_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_dual_mass.sbatch")
root=$base/runs/paired_dual_mass_1760088
old=$base/runs/paired_dual64_from_1760079
diag=$base/runs/lcdm_grid64_links_1759279
cd "$root"
mapfile -t configs < <(tail -n +2 cases.txt)
read -r name lev control n build parent inputs beta <<< "${configs[${SLURM_ARRAY_TASK_ID:?}]}"
built=$base/builds/$build
digest=${2:?stage digest}
check() {
    echo "$digest  stage.sha256"|sha256sum --status -c
    sha256sum --status -c stage.sha256 parents.sha256
    (cd "$diag"; sha256sum -c --status inputs.sha256 raw.sha256)
    (cd "$old"; sha256sum -c --status "$name/inputs.sha256" "$name/raw.sha256")
    cmp "$name/run/effective.nml" "$old/$name/run/effective.nml"
    (cd "$built";sha256sum --status -c inputs.sha256)
    (cd "$base/$inputs";sha256sum --status -c "$base/runs/$parent/paired_inputs.sha256")
    for l in "$lev" "$((lev+1))";do
        test "$(realpath -e "$name/ic$l")" = "$base/$inputs/paired/lcdm/ic$l"
    done
    grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "$built/source/patch/lagRamses/amr_step.jaehyun.f90"
}
check
git -C "$repo" diff --quiet "$(cat "$built/revision.txt")" "$rev" -- . ':(exclude)provenance'
test -z "$(find "$name/run" -mindepth 1 ! -name effective.nml -print -quit)"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 268435456
mkdir "$name/execution"
trap 'if [[ ! -f "$name/COMPLETE" ]]; then touch "$name/REVIEW_REQUIRED";fi' EXIT
cp "$0" "$name/job.sbatch"
echo "array=$SLURM_ARRAY_JOB_ID case=$name job=$SLURM_JOB_ID build=$build runner=$rev free_bytes=$free" > "$name/launch.txt"
echo "$rev" > "$name/revision.txt"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
cp "$diag/execution/ramses_final3d" "$name/execution/"
exe=$root/$name/execution/ramses_final3d
cmp "$exe" "$diag/execution/ramses_final3d"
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
   [[ $(stat -c%s "$name/run/entropy.bin") != $((2*4544*8**(lev-4)*5*8)) ]] || \
   [[ $(stat -c%s "$name/run/gas_base.bin") != $(((n+1)*4105*8)) ]];then
    failed=1
fi
if ! grep -Fq 'FFTW3 CPU direct Poisson solver enabled' "$log" || ! grep -Fq 'FFT direct solve DONE' "$log";then failed=1;fi
if [[ $failed == 0 ]];then
    echo "$name DONE" > "$name/status.txt"
else
    echo "$name REVIEW $status" > "$name/status.txt"
fi
check
sha256sum --status -c "$name/inputs.sha256"
shopt -s nullglob
grep '^ *RAR_CDM_EXACT_V2 ' "$log" > "$name/exact.txt"
test "$(wc -l < "$name/exact.txt")" = 121
for f in entropy.bin gas_base.bin paired_force_6.tsv paired_force_7.tsv;do
   cmp "$name/run/$f" "$old/$name/run/$f"
done
for label in 'RAR_SONIC_BUDGET' 'RAR_GLOBAL_INVENTORY_V1';do
   cmp <(grep "$label" "$log") <(grep "$label" "$old/$name/run/run.log")
done
sha256sum "$name"/{inputs.sha256,status.txt,exact.txt,run/*} > "$name/raw.sha256"
test "$failed" = 0
echo DUAL_MASS_REPLAY > "$name/COMPLETE"
