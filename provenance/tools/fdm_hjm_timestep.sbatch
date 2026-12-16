#!/bin/bash
#SBATCH --job-name=rar-fdm-hjm-dt
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_timestep_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_timestep_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the experiment revision}
tool=provenance/tools/fdm_hjm_timestep
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
build=$base/builds/bimond_rational_1766355
baseline=$base/runs/fdm_hjm_force_1766416_2
uniform=$base/runs/fdm_uniform_projection_1766280
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum --strict --status -c payload.sha256)
binary=$build/ramses_final3d
binary_revision=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
git -C "$repo" diff --quiet "$binary_revision" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
(cd "$baseline"; grep -Fxq FDM_HJM_FORCE_EVOLVED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$uniform"; grep -Fxq FDM_UNIFORM_PROJECTION_MEASURED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/fdm_hjm_timestep_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/{check_fdm_clock,check_fdm_interface_flux}.py \
    provenance/tools/{fdm_hjm_timestep,fdm_hjm_force_convergence,fdm_amr_interface,fdm_amr_seed_phase_control,fdm_amr_seed_phase,fdm_amr_composite_native,fdm_timestep_convergence,fdm_uniform_projection,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
ln -s "$baseline/"{ic,ic_fine} .
sed -e 's/^ aexp_step_limit=0.00078125$/ aexp_step_limit=0.000390625/' \
    -e 's/^ noutput=2$/ noutput=1/' -e 's/^ aout=0.009899999778717757,0.0101$/ aout=0.0101/' \
    -e 's/^ tout=1.0d100,1.0d100$/ tout=1.0d100/' "$baseline/effective.nml" > effective.nml
for setting in 'levelmin=7' 'levelmax=8' 'ngridtot=480000' 'ic_refmap_fixed=.true.' 'nrestart=0' \
    'nsubcycle=2,1' 'aexp_step_limit=0.000390625' 'nstepmax=32' 'fdm_use_hjm=.true.' 'fdm_hjm_qp=.true.' \
    'noutput=1' 'match_aout=.true.' 'aout=0.0101' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' \
    'cosmo=.true.' 'hydro=.true.' 'poisson=.true.' 'use_fdm=.true.' 'use_fftw=.true.' 'pic=.false.' \
    'sink=.false.' 'rt=.false.' 'use_mond=.false.' 'dust_mass_enabled=.false.' 'metal=.false.' 'cooling=.false.' \
    't_star=0.0' 'eps_star=0.0' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq " $setting" effective.nml
done
printf '%s\n' 'Short fixed two-rank HJM-wave time refinement with the same binary and ICs.' \
    'One full HDF5 snapshot at a=0.0101, expected about 540 MB, cap 750 MiB, no backups.' \
    'Initial density read from the existing baseline snapshot.' \
    "effective=$root/effective.nml" "Free bytes before launch: $free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt provenance/tools/*.py tests/*.py \
    "$binary" "$build/payload.sha256" "$baseline/artifacts.sha256" "$uniform/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 PYTHONPATH=$root/tests
export RAR_FDM_CLOCK=1 RAR_FDM_HJM_SUBCYCLE=1 RAR_FDM_FLUX_AUDIT=1
srun --mpi=pmi2 --ntasks=2 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
for marker in 'Run completed' 'FFT direct solve DONE' 'qp on fluid=T' 'RAR_FDM_POISSON_BACKGROUND_V1'; do
    grep -Fq "$marker" run.log
done
if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
shopt -s nullglob
dumps=(output_[0-9]* backup_[0-9]*)
test "${#dumps[@]}" -eq 1
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -le "$((750*1024*1024))"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" "$baseline" "$root" "$uniform/mesh256" > timestep.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 timestep.json run.log output_00001/{data_00001.h5,dm_run_provenance_00001.txt} > artifacts.sha256
printf '%s\n' FDM_HJM_TIMESTEP_MEASURED > COMPLETE
