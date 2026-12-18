#!/bin/bash
#SBATCH --job-name=rar-q14-predict
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=320G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_dual_predict_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_dual_predict_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_dual_predict.sbatch")
root=$base/runs/peak_dual_predict_$SLURM_JOB_ID
prior=$base/runs/peak_dual_l14_1776485
build=$base/builds/peak_dual_birth_1776581
cd "$root"
mkdir claimed
test "$rev" = "$(cat revision.txt)"
test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
(cd "$prior";grep -Fxq "DUAL_MASK_STEP_VERIFIED" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
grep -Fxq QUMOND_CHEB8=1 "$build/build_options.txt"
sed -e 's/^ nstepmax=1$/ nstepmax=8/' -e 's/^ slope_type=2$/ slope_type=1/' "$prior/effective.nml" | cmp - effective.nml
cp "$build/source/bin/ramses_final3d" .
cp "$prior"/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
cp "$prior/summary.json" baseline.json
parent=$base/runs/peak_parent_qepoch_minmod_1774530
(cd "$parent";grep -Fxq Q100_EPOCH_VERIFIED COMPLETE;grep '  rank_0.log$' artifacts.sha256 | sha256sum --strict --status -c -)
cp "$parent/rank_0.log" parent.log
for name in ic{8..14} ssp;do ln -s "$prior/$name" .;done
ref=$base/runs/peak_dual_series_1776625
(cd "$ref";sha256sum --strict --status -c inputs.sha256)
cmp "$ref/ramses_final3d" ramses_final3d
sed -e 's/^ nstepmax=9$/ nstepmax=8/' -e 's/^ foutput=8$/ foutput=1000000000/' "$ref/effective.nml" | cmp - effective.nml
for f in ic*/ic_* ssp/*;do test "$(realpath "$f")" = "$(realpath "$ref/$f")";done
echo "Short L14 QUMOND hydro from z=99. $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Eight steps with secant initial guesses and no dumps, 2 GiB budget free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt baseline.json parent.log ramses_final3d *.py ic*/ic_* ssp/* "$build/artifacts.sha256" "$prior/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
level=14

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key;do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Two finest cells in fractional box units for this no-birth startup test.
width=0.000244140625
if [[ $level == 14 ]];then width=0.0001220703125;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
export RAR_QUMOND_SECANT_GUESS=1 RAR_QUMOND_GUESS_SAMPLE=1
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 0
test "${#backups[@]}" = 0
grep -q 'Run completed' rank_0.log
grep -q 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -q 'RAR_QUMOND_SECANT_GUESS_V1' rank_0.log
test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 rank_0.log)" = 8
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 2147483648
sha256sum rank_*.log > full.sha256
sha256sum job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 > artifacts.sha256
echo DUAL_PREDICT_FINISHED > COMPLETE
