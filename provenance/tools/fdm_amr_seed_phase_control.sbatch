#!/bin/bash
#SBATCH --job-name=rar-fdm-phase-control
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_seed_phase_control_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_seed_phase_control_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the experiment revision}
build_job=${2:?Pass the build job}
[[ "$build_job" =~ ^[1-9][0-9]*$ ]]
build=$base/builds/bimond_rational_$build_job
baseline=$base/runs/fdm_amr_composite_native_1766242
anchor=$base/runs/fdm_amr_uniform_reference_1766179
tool=provenance/tools/fdm_amr_seed_phase_control
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum --strict --status -c payload.sha256)
binary_revision=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
git -C "$repo" diff --quiet "$binary_revision" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
binary=$build/ramses_final3d
grep -aFq RAR_FDM_INTERPOLATE_SEED_PHASE_V1 "$binary"

grep -Fxq FDM_AMR_COMPOSITE_NATIVE_MEASURED "$baseline/COMPLETE"
grep -Fxq FDM_AMR_UNIFORM_REFERENCE_MEASURED "$anchor/COMPLETE"
for reference in "$baseline" "$anchor"; do
    (cd "$reference"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/fdm_amr_seed_phase_control_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_seed_phase_control,fdm_amr_seed_phase,fdm_amr_composite_native,fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
cp "$baseline/composite_wave/effective.nml" effective.nml
ln -s "$baseline/composite_wave/"{ic,ic_fine} .
for key in 'levelmin=6' 'levelmax=7' 'ic_refmap_fixed=.true.' 'nsubcycle=1,1' 'nrestart=0' \
    'fdm_composite_kinetic=.true.' 'fdm_use_hjm=.false.' 'noutput=2' \
    'aout=0.009899999778717757,0.0101' 'tout=1.0d100,1.0d100' \
    'foutput=1000000000' 'fbackup=1000000000' 'hydro=.true.' 'poisson=.true.' \
    'use_fdm=.true.' 'use_fftw=.true.' 'pic=.false.' 'sink=.false.' 'rt=.false.' \
    'use_mond=.false.' 'dust_mass_enabled=.false.' 'metal=.false.' 'cooling=.false.' \
    't_star=0.0' 'eps_star=0.0' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq " $key" effective.nml
done
printf '%s\n' 'Phase-only fixed-patch composite FDM and gas comparison.' \
    'Output noutput=2, aout=0.009899999778717757,0.0101, matches the existing baseline.' \
    'Two HDF5 snapshots of about 67.6 MB each, capped at 160 MiB per payload. Zero backups.' \
    'An extra snapshot would change time intervals when match_aout is true.' \
    "effective=$root/effective.nml" "Free bytes before launch: $free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt effective.nml tests/*.py provenance/tools/*.py \
    "$binary" "$build/payload.sha256" "$baseline/artifacts.sha256" "$anchor/artifacts.sha256" > inputs.sha256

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
for marker in 'Run completed' 'FFT direct solve DONE' 'RAR_FDM_COMPOSITE_STEP_V1' 'RAR_FDM_INTERPOLATE_SEED_PHASE_V1'; do
    grep -Fq "$marker" run.log
done
if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
shopt -s nullglob
snapshots=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#snapshots[@]}" -eq 2
test "${#backups[@]}" -eq 0
for id in 00001 00002; do
    test -f "output_$id/COMPLETE"
    test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((160*1024*1024))"
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" \
    "$root" "$baseline/composite_wave" "$anchor/uniform" > phase_control.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 phase_control.json run.log output_*/{data_*.h5,dm_run_provenance_*.txt} > artifacts.sha256
printf '%s\n' FDM_AMR_SEED_PHASE_CONTROL_MEASURED > COMPLETE
