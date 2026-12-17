#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-z95
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_early_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_early_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full analysis revision}
reader=$base/runs/fdm_g434_parent_reader_${2:?native FDM gate job}
source=$base/initial_conditions/fdm_g434_parent_ic_1767429
build=$base/builds/bimond_rational_1766507
runner=provenance/tools/fdm_g434_parent_early.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
(cd "$reader"; grep -Fxq FDM_GROUP434_L9_READER_AND_STEP_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256)
parent=$(cat "$reader/parent_path.txt")
(cd "$parent"; grep -Fxq FDM_GROUP434_L9_IC_COMPLETE COMPLETE; sha256sum -c --status artifacts.sha256)
(cd "$source"; grep -Fxq FDM_GROUP434_COMMON_PHASE_IC_COMPLETE COMPLETE; grep -E '  ic/ic_delta[bc]$' artifacts.sha256 | sha256sum -c --status)
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum -c --status payload.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
budget=42949672960
test "$free" -gt "$budget"
root=$base/runs/fdm_g434_parent_early_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$reader/executable_revision.txt" .
printf '%s\n' "$parent" > parent_path.txt
cp "$0" job.sbatch
ln -s "$parent/ic" ic9
sed -e 's/^ nstepmax=1$/ nstepmax=128/' -e 's/^ aexp_step_limit=0.0001$/ aexp_step_limit=0.002/' \
    -e 's/^ aout=1.1$/ aout=0.010416666666666666/' -e '/^ outformat=/a\ match_aout=.true.' \
    "$reader/effective.nml" > effective.nml
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'sink=.false.' 'rt=.false.' 'use_fdm=.true.' 'use_mond=.false.' 'use_fftw=.true.' 'levelmin=9' 'levelmax=9' 'nstepmax=128' 'aexp_step_limit=0.002' 'noutput=1' 'aout=0.010416666666666666' 'match_aout=.true.' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'cooling=.false.' 'metal=.false.' 'agn=.false.' 'dust_mass_enabled=.false.' 'fdm_use_hjm=.false.'; do
    grep -Fxq " $setting" effective.nml
done
for name in fdm_g434_parent_early fdm_g434_phase_resolution qumond_parent_spectra lcdm_g434_music_replay analyze_qumond_spherical_reference; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:tests/check_fdm_clock.py" > check_fdm_clock.py
printf '%s\n' 'FDM L9 parent short adiabatic evolution from z99 to z95. The matched L8 initial Fourier support is held fixed at initialization. Cooling, star formation, sink, AGN, dust and radiation transport are inactive for this early wave test.' 'One final HDF5 snapshot at a=1/96, z95, estimated from the 128-cubed prior at 31.15 GB (29 GiB). Maximum output budget 40 GiB. No backups or other dumps.' "noutput=1 aout=0.010416666666666666 tout=1e100 foutput=fbackup=1e9 effective=$root/effective.nml free_bytes=$free budget_bytes=$budget" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt executable_revision.txt parent_path.txt effective.nml output_policy.txt *.py "$parent/artifacts.sha256" "$build/ramses_final3d" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
for key in ${!RAR_@}; do unset "$key"; done
export RAR_FDM_CLOCK=1
srun --mpi=pmi2 --ntasks=32 --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#outputs[@]}" = 1
test "${#backups[@]}" = 0
test -f output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -lt "$budget"
srun --ntasks=1 --cpus-per-task=2 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B fdm_g434_parent_early.py output_00001/data_00001.h5 "$source/ic" > early.json
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log early.json output_00001/{COMPLETE,data_00001.h5,info_00001.txt} > artifacts.sha256
echo FDM_GROUP434_L9_Z95_MEASURED > COMPLETE
