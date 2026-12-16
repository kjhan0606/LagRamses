#!/bin/bash
#SBATCH --job-name=rar-fdm-hjm-seed
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --array=1-2
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_seed_sampling_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_hjm_seed_sampling_%A_%a.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the experiment revision}
build_id=${2:?Pass the build job}
mode=${3:?Pass gate or measure}
[[ "$build_id" =~ ^[1-9][0-9]*$ ]]
[[ "$mode" == gate || "$mode" == measure ]]
tool=provenance/tools/fdm_hjm_seed_sampling
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
build=$base/builds/bimond_rational_$build_id
level=${4:-7}
[[ "$level" == 6 || "$level" == 7 ]]
grids=480000
approx_size=540
max_size=750
baseline=$base/runs/fdm_hjm_force_1766416_2
if [[ "$level" == 6 ]]; then
    grids=120000
    approx_size=68
    max_size=160
    baseline=$base/runs/fdm_hjm_force_1766409_1
fi
uniform=$base/runs/fdm_uniform_projection_1766280
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum --strict --status -c payload.sha256)
binary=$build/ramses_final3d
binary_revision=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
git -C "$repo" diff --quiet "$binary_revision" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
(cd "$baseline"; grep -Fxq FDM_HJM_FORCE_EVOLVED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$uniform"; grep -Fxq FDM_UNIFORM_PROJECTION_MEASURED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 1073741824
seed_mode=${SLURM_ARRAY_TASK_ID:?}
[[ "$seed_mode" == 1 || "$seed_mode" == 2 ]]
root=$base/runs/fdm_hjm_seed_sampling_${SLURM_ARRAY_JOB_ID}_$seed_mode
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/{check_fdm_clock,check_fdm_interface_flux}.py \
    provenance/tools/{fdm_hjm_seed_sampling,fdm_hjm_force_convergence,fdm_amr_interface,fdm_amr_seed_phase_control,fdm_amr_seed_phase,fdm_amr_composite_native,fdm_timestep_convergence,fdm_uniform_projection,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
ln -s "$baseline/"{ic,ic_fine} .
steps=32
storage="Two HDF5 snapshots of roughly $approx_size MB each, with a cap of $max_size MiB each. Zero backups."
if [[ "$mode" == gate ]]; then
    steps=1
    storage='Unreachable scheduled output. Zero snapshots and backups.'
fi
sed -e "/^ fdm_use_hjm=.true.$/a\ fdm_hjm_seed_prolongation=$seed_mode" \
    -e "s/^ nstepmax=32$/ nstepmax=$steps/" "$baseline/effective.nml" > effective.nml
outputs=2
times='0.009899999778717757,0.0101'
clock_limits='1.0d100,1.0d100'
if [[ "$mode" == gate ]]; then
    outputs=1
    times=1.1
    clock_limits=1.0d100
    sed -i -e "s/^ noutput=2$/ noutput=$outputs/" -e "s/^ aout=.*/ aout=$times/" \
        -e "s/^ tout=.*/ tout=$clock_limits/" effective.nml
fi
for setting in "levelmin=$level" "levelmax=$((level+1))" "ngridtot=$grids" 'ic_refmap_fixed=.true.' 'nrestart=0' \
    'nsubcycle=2,1' 'aexp_step_limit=0.00078125' "nstepmax=$steps" 'fdm_use_hjm=.true.' \
    "fdm_hjm_seed_prolongation=$seed_mode" 'fdm_hjm_qp=.true.' 'fdm_kinetic=1' \
    "noutput=$outputs" 'match_aout=.true.' "aout=$times" "tout=$clock_limits" 'foutput=1000000000' 'fbackup=1000000000' \
    'cosmo=.true.' 'hydro=.true.' 'poisson=.true.' 'use_fdm=.true.' 'use_fftw=.true.' 'pic=.false.' \
    'sink=.false.' 'rt=.false.' 'use_mond=.false.' 'dust_mass_enabled=.false.' 'metal=.false.' 'cooling=.false.' \
    't_star=0.0' 'eps_star=0.0' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq " $setting" effective.nml
done
printf '%s\n' "Two-rank fixed $((2**level)) cubed HJM-wave seed comparison. Stage $mode, seed mode $seed_mode." \
    "Output policy: noutput=$outputs at a=$times. $storage" \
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
for marker in 'Run completed' 'FFT direct solve DONE' 'RAR_FDM_HJM_SEED_PROLONGATION_V1'; do
    grep -Fq "$marker" run.log
done
if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
shopt -s nullglob
dumps=(output_[0-9]* backup_[0-9]*)
payload=()
if [[ "$mode" == measure ]]; then
    test "${#dumps[@]}" -eq 2
    for id in 00001 00002; do
        test -f "output_$id/COMPLETE"
        test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((max_size*1024*1024))"
    done
    payload=(output_*/{data_*.h5,dm_run_provenance_*.txt})
else
    test "${#dumps[@]}" -eq 0
fi
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" "$mode" "$seed_mode" "$baseline" "$root" "$uniform/mesh256" --base-level "$level" > seed_sampling.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 seed_sampling.json run.log "${payload[@]}" > artifacts.sha256
printf '%s\n' FDM_HJM_SEED_SAMPLING_VERIFIED > COMPLETE
