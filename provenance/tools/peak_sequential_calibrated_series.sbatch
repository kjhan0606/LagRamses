#!/bin/bash
#SBATCH --job-name=rar-q14-seq-start
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=05:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_sequential_calibrated_series_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_sequential_calibrated_series_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?pinned analysis revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_sequential_calibrated_series.sbatch")
old=$base/runs/peak_dual_series_1782177
build=$base/builds/astra_sequential_seed_build_1782656
root=$base/runs/peak_sequential_calibrated_series_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
test "$SLURM_NTASKS" = 16
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$old";grep -Fxq REFERENCE_SERIES_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
(cd "$build";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 objects.sha256)
grep -Fxq 61fafdb7a66ce8589c9a961f2166956401a96b46 "$build/revision.txt"
grep -Fxq QUMOND_CHEB8=1 "$build/build_options.txt"
grep -Fxq NVAR=19 "$build/build_options.txt"
grep -Fq 'RAR_QUMOND_SEQUENTIAL_SEED' "$build/source/patch/lagRamses/poisson_commons.f90"
grep -Fq 'cooling_extended_iterations' "$build/source/patch/cuRamses/cooling_module.f90"
cp "$old"/{effective.nml,baseline.json,parent.log,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
cp "$old/summary.json" old_summary.json
cp "$build/source/bin/ramses_final3d" .
for name in ic{8..14} ssp;do ln -s "$old/$name" .;done
for setting in nrestart=0 nstepmax=9 noutput=1 aout=1.1 tout=1.0d100 foutput=8 fbackup=1000000000 \
    hydro=.true. cosmo=.true. use_mond=.true. use_fftw=.true. cooling=.true. metal=.true. \
    sink=.true. sink_AGN=.true. agn=.true. create_sinks=.true. rt=.false. dust_mass_enabled=.false. \
    abort_on_mg_nonconvergence=.true.;do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
if grep -Eq '^[[:space:]]*cooling_extended_iterations[[:space:]]*=' effective.nml;then exit 1;fi
git -C "$repo" show "$rev:provenance/tools/peak_dual_series.py" > audit_base.py
budget=$((32*1024**3))
free=$(df -B1 --output=avail .|tail -1)
((free > budget))
echo "Calibrated QUMOND L14 sequential-seed startup, $root/effective.nml; noutput=1 aout=1.1 tout=1e100 foutput=8 fbackup=1e9. One step-8 HDF5 checkpoint 12-16 GiB, no backups; budget=$budget free=$free." > output_policy.txt
sha256sum job.sbatch revision.txt effective.nml baseline.json parent.log old_summary.json output_policy.txt ramses_final3d *.py ic*/ic_* ssp/* \
    "$old"/{inputs.sha256,artifacts.sha256,full.sha256} "$build"/{inputs.sha256,artifacts.sha256,objects.sha256} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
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
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_SEQUENTIAL_SEED=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_QUMOND_SECANT_GUESS=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0001220703125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0001220703125
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log;do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$f";then exit 1;fi;done
shopt -s nullglob
outputs=(output_[0-9]*);backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1 && test "${outputs[0]}" = output_00001 && test "${#backups[@]}" = 0
test -f output_00001/COMPLETE
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB -c 'import audit_base; audit_base.main(127)' > summary.json
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - <<'PY'
import json
from pathlib import Path
import numpy as np
old,new=(json.loads(Path(name).read_text()) for name in ('old_summary.json','summary.json'))
assert old['checkpoint_step']==new['checkpoint_step']==8
for key in ('aexp','gas_mass','mask_mass'):
    np.testing.assert_allclose(new[key],old[key],rtol=1e-8,atol=0)
for key in ('rms','leaves'):
    np.testing.assert_allclose(new['checkpoint'][key],old['checkpoint'][key],rtol=1e-6,atol=0)
result={'scope':'No-birth early startup only; global agreement is not cellwise or late-time validation.',
        'relative_checkpoint_rms_force_difference':new['checkpoint']['rms']/old['checkpoint']['rms']-1,
        'old_source_mode':63,'new_source_mode':127,'aexp':new['aexp'][7]}
Path('comparison.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
PY
sha256sum --strict --status -c inputs.sha256
test "$(du -sb .|cut -f1)" -lt "$budget"
sha256sum rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} > full.sha256
sha256sum job.sbatch revision.txt effective.nml output_policy.txt inputs.sha256 timing.txt full.sha256 summary.json comparison.json > artifacts.sha256
echo CALIBRATED_SEQUENTIAL_START_VERIFIED > COMPLETE
