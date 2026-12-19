#!/bin/bash
#SBATCH --job-name=rar-q14-mpi-step
#SBATCH --partition=normal
#SBATCH --ntasks=80
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_shared_mpi_step_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_shared_mpi_step_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_shared_mpi_step.sbatch")
reference=$base/runs/peak_dual_series_1782177
root=$base/runs/peak_shared_mpi_step_${SLURM_JOB_ID:?}
cd "$root"
grep -Fxq "$SLURM_JOB_ID" AUDITED
grep -Fxq "$rev" revision.txt
sha256sum --strict --status -c approved.sha256
mkdir claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch

test "$SLURM_NTASKS" = 80
test "${SLURM_JOB_NUM_NODES:?}" -ge 2
(cd "$reference"; grep -Fxq REFERENCE_SERIES_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
sed -e 's/^ ngridtot=40000000$/ ngridtot=200000000/' -e 's/^ nstepmax=9$/ nstepmax=1/' -e 's/^ foutput=8$/ foutput=1000000000/' "$reference/effective.nml" | cmp - effective.nml
for setting in ngridtot=200000000 nstepmax=1 nrestart=0 noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 \
    hydro=.true. cosmo=.true. use_mond=.true. use_fftw=.true. cooling=.true. metal=.true. \
    rt=.false. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
cp "$reference/ramses_final3d" .
for d in ic{8..14} ssp;do ln -s "$reference/$d" .;done
git -C "$repo" show "$rev:provenance/tools/peak_shared_mpi_compare.py" > compare.py
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 17179869184
printf '%s\n' "Calibrated L14 QUMOND hydro first step; $root/effective.nml; noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No snapshots or backups. Log budget 8 GiB, free bytes=$free." > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt ramses_final3d compare.py "$reference/inputs.sha256" "$reference/artifacts.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONOPTIMIZE PYTHONPATH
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
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_QUMOND_SECANT_GUESS=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0001220703125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0001220703125
srun --mpi=pmi2 --cpu-bind=cores hostname > placement.txt
test "$(wc -l < placement.txt)" -eq 80
test "$(sort -u placement.txt | wc -l)" -ge 2
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
for f in rank_*.log;do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f";then exit 1;fi;done
shopt -s nullglob
outputs=(output_[0-9]*); backups=(backup_[0-9]*)
test "${#outputs[@]}" = 0 && test "${#backups[@]}" = 0
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB compare.py "$reference/rank_0.log" rank_0.log > comparison.json
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt 8589934592
sha256sum inputs.sha256 placement.txt timing.txt rank_*.log comparison.json > artifacts.sha256
echo SHARED_MPI_FIRST_STEP_VERIFIED > COMPLETE
