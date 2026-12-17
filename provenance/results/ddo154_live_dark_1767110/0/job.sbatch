#!/bin/bash
#SBATCH --job-name=rar-ddo154-live-dark
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=0,2
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_dark_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_live_dark_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision}
level=${2:-7}
[[ "$level" == 7 || "$level" == 8 ]]
tool=provenance/tools/ddo154_live_qumond_seed
script=provenance/tools/ddo154_live_dark_seed
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
build=$base/builds/bimond_rational_${3:?verified direct wave build}
task=${SLURM_ARRAY_TASK_ID:?}
if [[ "$task" == 0 ]]; then model=nfw; fdm=.false.; else model=fdm; fdm=.true.; fi
source=$base/analysis/ddo154_hydrostatic_${4:?periodic halo array}_$task
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum --strict --status -c payload.sha256)
(cd "$source"; grep -Fxq DDO154_HYDROSTATIC_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
root=$base/runs/ddo154_live_dark_${SLURM_ARRAY_JOB_ID:?}_$task
budget=$((2*1024**3))
icbudget=$((128*1024**2))
if [[ "$level" == 8 ]]; then budget=$((8*1024**3)); icbudget=$((512*1024**2)); fi
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt "$((budget+icbudget))"
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$source/halo_density_code.dat" .
git -C "$repo" archive "$rev" provenance/tools/{ddo154_live_qumond_seed,analyze_qumond_spherical_reference}.py |tar xf -
for name in star hi; do
    git -C "$repo" show "$rev:provenance/results/ddo154_fixed_source_inputs_20261202/${name}_profile_code.dat" > "${name}_profile_input.dat"
done
git -C "$repo" show "$rev:provenance/results/ddo154_fixed_source_inputs_20261202/source_contract.json" > source_contract.json
export OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" prepare "$source/equilibrium_octant.npz" --level "$level" --model "$model"
for line in cosmo=.false. hydro=.true. pic=.false. poisson=.true. static=.false. sink=.false. rt=.false. use_mond=.false. use_fftw=.true. "use_fdm=$fdm" "levelmin=$level" "levelmax=$level" nstepmax=1 noutput=1 aout=1.1 tout=1.0d100 foutput=1 fbackup=1000000000 cooling=.false. metal=.false. t_star=0. eps_star=0. dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true.; do
    grep -Fxq " $line" effective.nml
done
printf '%s\n' "Live isolated $model gas first-step test. Fixed stars and spherical halo density, no fixed gas." \
    "noutput=1, aout=1.1, tout=1e100, foutput=1 after first coarse step, fbackup=1e9, no backups." \
    "One HDF5 snapshot at scale factor 1, estimated 0.50 GiB at 128 cubed, 4.0 GiB at 256 cubed; cap bytes $budget." \
    "IC storage cap bytes $icbudget, free bytes $free, effective=$root/effective.nml" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt seed.json *_profile*.dat source_contract.json halo_density_code.dat ic/ic_* provenance/tools/*.py "$build/ramses_final3d" "$source/artifacts.sha256" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE
for key in ${!RAR_@}; do unset "$key"; done
export RAR_GLOBAL_INVENTORY=1
if [[ "$model" == fdm ]]; then export RAR_FDM_CLOCK=1; fi
srun --mpi=pmi2 --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1
for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|NaN detected|FDM WARNING' run.log; then exit 1; fi
if [[ "$model" == fdm ]]; then grep -Fq RAR_FDM_DIRECT_WAVE_IC_V1 run.log; fi
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1
test "${#backups[@]}" = 0
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -le "$budget"
env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB "$tool.py" verify output_00001/data_00001.h5 --workers "$SLURM_CPUS_PER_TASK"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 run.log verified.json output_00001/{COMPLETE,data_00001.h5,info_00001.txt} > artifacts.sha256
echo DDO154_LIVE_DARK_VERIFIED > COMPLETE
