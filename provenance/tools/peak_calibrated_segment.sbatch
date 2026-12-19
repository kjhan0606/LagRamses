#!/bin/bash
#SBATCH --job-name=rar-q14-cal-segment
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=22:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_segment_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_calibrated_segment_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_calibrated_segment.sbatch")
root=$base/runs/peak_calibrated_segment_$SLURM_JOB_ID
prior=$base/runs/peak_dual_series_1782177
cd "$root"
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c approved.sha256
mkdir claimed
trap 'touch FAILED' ERR

test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 34359738368
(cd "$prior";grep -Fxq REFERENCE_SERIES_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
resume=$base/runs/peak_calibrated_resume_1782448
mpi=$base/runs/peak_shared_mpi_step_1782719
(cd "$resume";grep -Fxq REFERENCE_DUAL_L14_RESUME_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
(cd "$mpi";grep -Fxq SHARED_MPI_FIRST_STEP_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cmp "$prior/ramses_final3d" "$resume/ramses_final3d"
cmp "$prior/ramses_final3d" "$mpi/ramses_final3d"
sed -e 's/^ nstepmax=9$/ nstepmax=161/' -e 's/^ foutput=1000000000$/ foutput=160/' "$resume/effective.nml" | cmp - effective.nml
for setting in nrestart=1 nstepmax=161 noutput=1 aout=1.1 tout=1.0d100 foutput=160 fbackup=1000000000 \
    hydro=.true. cosmo=.true. use_mond=.true. use_fftw=.true. cooling=.true. metal=.true. \
    rt=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
cp "$resume/summary.json" resume.json
cp "$prior/summary.json" series.json
cp "$mpi/comparison.json" mpi.json
printf 'job=%s\nmpi=%s\nresume=%s\nsupersedes=1782466\n' "$SLURM_JOB_ID" "$mpi" "$resume" > origin.txt
git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" > peak_dual_series.py
cp "$prior"/{ramses_final3d,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
test ! -e output_00002
ln -s "$prior/output_00001" .
for name in ic{8..14} ssp;do ln -s "$prior/$name" .;done
git -C "$repo" show "$rev:provenance/tools/peak_dual_segment.py" > audit.py
echo "Calibrated QUMOND zoom L14 restart 8 to 161. $root/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=160 fbackup=1e9. One step-160 checkpoint ~12-16 GiB. Budget 32 GiB free=$free" > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt *.json ramses_final3d *.py ssp/* "$prior"/{artifacts,full}.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
level=14

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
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
export RAR_HDF5_PRESERVE_HILBERT=1 RAR_QUMOND_SECANT_GUESS=1
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f"; then exit 1; fi; done
test -L output_00001
test -f output_00002/COMPLETE && test ! -L output_00002 || exit 1
test -z "$(find . -maxdepth 1 -name 'output_*' ! -name output_00001 ! -name output_00002 ! -name output_policy.txt -print -quit)"
test -z "$(find . -maxdepth 1 -name 'backup_*' -print -quit)"
env -u LD_LIBRARY_PATH "$py" -sB audit.py > summary.json
sha256sum --strict --status -c inputs.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
test "$(du -sb .|cut -f1)" -lt 34359738368
sha256sum rank_*.log output_00002/{COMPLETE,info_00002.txt,data_00002.h5} > full.sha256
sha256sum origin.txt job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 summary.json > artifacts.sha256
echo REFERENCE_DUAL_L14_SEGMENT_VERIFIED > COMPLETE
# Existing pinned consumers refer to this unused path. Publish only verified data.
ln -sT "$root" "$base/runs/peak_calibrated_segment_1782466"
