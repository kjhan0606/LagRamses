#!/bin/bash
#SBATCH --job-name=rar-fdm-mean-hires
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_poisson_hires_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_poisson_hires_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the measurement revision}
tool=provenance/tools/fdm_amr_poisson_hires
build=$base/builds/bimond_rational_1766355
original=$base/runs/fdm_amr_composite_spatial_1766266
middle=$base/runs/fdm_amr_seed_phase_control_1766357
reference=$base/runs/fdm_uniform_projection_1766280
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum --strict --status -c payload.sha256)
binary_revision=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
git -C "$repo" diff --quiet "$binary_revision" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
binary=$build/ramses_final3d
for run in "$original" "$middle" "$reference"; do
    (cd "$run"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
grep -Fxq FDM_AMR_COMPOSITE_SPATIAL_MEASURED "$original/COMPLETE"
grep -Fxq FDM_AMR_SEED_PHASE_CONTROL_MEASURED "$middle/COMPLETE"
grep -Fxq FDM_UNIFORM_PROJECTION_MEASURED "$reference/COMPLETE"
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/fdm_amr_poisson_hires_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_poisson_hires,fdm_amr_poisson_background,fdm_amr_seed_phase_control,fdm_amr_seed_phase,fdm_uniform_projection,fdm_amr_composite_native,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
ln -s "$original/mesh128/"{ic,ic_fine} .
sed -e 's/^ noutput=2$/ noutput=1/' \
    -e 's/^ aout=0.009899999778717757,0.0101$/ aout=0.0101/' \
    -e 's/^ tout=1.0d100,1.0d100$/ tout=1.0d100/' \
    "$original/mesh128/effective.nml" > effective.nml
for key in 'levelmin=7' 'levelmax=8' 'ngridtot=480000' 'ic_refmap_fixed=.true.' 'nsubcycle=1,1' \
    'nrestart=0' 'fdm_composite_kinetic=.true.' 'fdm_use_hjm=.false.' 'noutput=1' \
    'aout=0.0101' 'tout=1.0d100' 'match_aout=.true.' 'foutput=1000000000' 'fbackup=1000000000' \
    'cosmo=.true.' 'hydro=.true.' 'poisson=.true.' 'use_fdm=.true.' 'use_fftw=.true.' \
    'pic=.false.' 'sink=.false.' 'rt=.false.' 'use_mond=.false.' 'dust_mass_enabled=.false.' \
    'metal=.false.' 'cooling=.false.' 't_star=0.0' 'eps_star=0.0' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq " $key" effective.nml
done
printf '%s\n' 'Short evolution test for corrected FDM Poisson gravity on fixed 128/256 composite mesh.' \
    'One full HDF5 snapshot at a=0.0101, expected 539870192 bytes and capped at 750 MiB. No backups.' \
    'Reuse the initial density output of job 1766266. Fine-phase interpolation rotates psi at fixed initial density.' \
    "effective=$root/effective.nml" "Free bytes before launch: $free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt tests/*.py provenance/tools/*.py \
    "$binary" "$build/payload.sha256" "$original/artifacts.sha256" "$middle/artifacts.sha256" \
    "$reference/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 PYTHONPATH=$root/tests
export RAR_FDM_CLOCK=1 RAR_FDM_INTERPOLATE_SEED_PHASE=1
test -s ic/ic_deltac && test -s ic_fine/ic_deltab
srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
for marker in 'Run completed' 'FFT direct solve DONE' 'RAR_FDM_COMPOSITE_STEP_V1' 'RAR_FDM_POISSON_BACKGROUND_V1'; do
    grep -Fq "$marker" run.log
done
if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
shopt -s nullglob
dumps=(output_[0-9]* backup_[0-9]*)
test "${#dumps[@]}" -eq 1
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -le "$((750*1024*1024))"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" \
    "$root" "$original/mesh128" "$middle" "$reference/mesh256" > hires.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 hires.json run.log output_00001/{data_00001.h5,dm_run_provenance_00001.txt} > artifacts.sha256
printf '%s\n' FDM_AMR_POISSON_HIRES_MEASURED > COMPLETE
