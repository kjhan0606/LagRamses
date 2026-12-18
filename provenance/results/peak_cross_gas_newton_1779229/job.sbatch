#!/bin/bash
#SBATCH --job-name=rar-cross-step
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=320G
#SBATCH --time=02:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cross_gas_step_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cross_gas_step_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_cross_gas_step.sbatch")
mode=${2:-qumond}
case "$mode" in
    qumond) tag=step; mond=true ;;
    newton) tag=newton; mond=false ;;
    *) exit 2 ;;
esac
root=$base/runs/peak_cross_gas_${tag}_$SLURM_JOB_ID
prior=$base/runs/peak_pilot_l14_1775743_q
build=$base/builds/peak_dual_birth_1776473
ic=$base/analysis/peak_cross_gas_ic_1779185
cd "$root"
sha256sum --strict --status -c approved.sha256
mkdir claimed
cmp "$ic/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/peak_cross_gas_ic_1779185/artifacts.sha256")
(cd "$ic";grep -Fxq CROSS_GAS_IC_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 fields.sha256)
test "$rev" = "$(cat revision.txt)"
test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 8589934592
(cd "$prior";grep -Fxq "L14_FIRST_STEP_VERIFIED q" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
sed -e "s/^ use_mond=.true.$/ use_mond=.$mond./" -e '/^ ivar_refine=0$/a\ rar_composite_birth=.true.\n rar_birth_level=14\n rar_birth_cut=0.5' "$prior/effective.nml" | cmp - effective.nml
grep -Fxq " use_mond=.$mond." effective.nml
cp "$build/source/bin/ramses_final3d" .
cp "$prior"/{registration.json,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
cp "$prior/summary.json" baseline.json
ln -s "$base/runs/peak_pilot_l14_1775743_l" lcdm
(cd lcdm;grep -E '  ic[0-9]+/ic_pvar_00013$' inputs.sha256 | sha256sum --strict --status -c -)
ln -s "$prior/ssp" .
for name in ic{8..14};do
    ln -s "$ic/$name" .
done
git -C "$repo" show "$rev:provenance/tools/peak_dual_mask.py" > peak_dual_mask.py
echo "L14 $mode with LCDM gas perturbations, dual tracer first step z=99. $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No dumps or backups. Budget 8 GiB free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt registration.json baseline.json ramses_final3d *.py ic*/ic_* ssp/* "$build/artifacts.sha256" "$prior/artifacts.sha256" lcdm/inputs.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
level=14
"$py" -sB peak_dual_mask.py inputs > masks.json
cmp "$ic/masks.json" masks.json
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
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
# Two finest cells in fractional box units for this no-birth startup test.
width=0.000244140625
if [[ $level == 14 ]];then width=0.0001220703125;fi
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=$width RAR_NATIVE_SINK_CLOUD_WIDTH=$width
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 0 && test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH "$py" -sB peak_dual_mask.py cross "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 8589934592
sha256sum job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt rank_*.log summary.json masks.json > artifacts.sha256
echo CROSS_GAS_STEP_VERIFIED > COMPLETE
