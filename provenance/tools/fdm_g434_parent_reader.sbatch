#!/bin/bash
#SBATCH --job-name=rar-fdm-g434-l9-gate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem=320G
#SBATCH --time=01:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_g434_parent_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full analysis revision}
parent=$base/initial_conditions/fdm_g434_parent_resample_${2:?L9 IC job}
build=$base/builds/bimond_rational_1766507
runner=provenance/tools/fdm_g434_parent_reader.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
grep -Fxq FDM_GROUP434_L9_IC_COMPLETE "$parent/COMPLETE"
test ! -e "$parent/FAILED"
(cd "$parent"; sha256sum -c --status artifacts.sha256)
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum -c --status payload.sha256)
expected_revision=4e1fa220c1bbdb92fccbd24a5a16ef0437cd8862
test "$(awk '$1=="commit"{print $2;exit}' "$build/revision.txt")" = "$expected_revision"
printf 'c161cf11c1fc7d24f6fbdf673efa8a129c9bf09e4c23c59349db6f815b07e5ee  %s\n' "$build/ramses_final3d" | sha256sum -c --status
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 1073741824
root=$base/runs/fdm_g434_parent_reader_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$expected_revision" > executable_revision.txt
printf '%s\n' "$parent" > parent_path.txt
cp "$0" job.sbatch
ln -s "$parent/ic" ic9
git -C "$repo" show "$rev:provenance/tools/fdm_g434_parent_reader.nml" > effective.nml
git -C "$repo" show "$rev:provenance/tools/fdm_g434_parent_reader.py" > verify.py
git -C "$repo" show "$rev:tests/check_fdm_clock.py" > check_fdm_clock.py
for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'poisson=.true.' 'sink=.false.' 'rt=.false.' 'use_fdm=.true.' 'use_mond=.false.' 'use_fftw=.true.' 'levelmin=9' 'levelmax=9' 'nstepmax=1' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'cooling=.false.' 'metal=.false.' 'agn=.false.' 'dust_mass_enabled=.false.' 'fdm_use_hjm=.false.'; do
    grep -Fxq " $setting" effective.nml
done
printf '%s\n' 'FDM 512 cubed reader and one accepted, adiabatic gas+wave step at z99. Original L8 band-limited Fourier fields. Uniform fixed mesh, no collisionless particles or star formation. CPU-only FFT Poisson and wave solver; 32 MPI ranks, 320 GiB allocation.' 'noutput=1, aout=1.1, tout=1e100, foutput=fbackup=1e9, so zero expected snapshots and backups.' "Effective namelist=$root/effective.nml. Free bytes=$free." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt executable_revision.txt parent_path.txt effective.nml verify.py check_fdm_clock.py output_policy.txt "$parent/artifacts.sha256" "$build/ramses_final3d" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
for key in ${!RAR_@}; do unset "$key"; done
export RAR_FDM_CLOCK=1
srun --mpi=pmi2 --ntasks=32 --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B verify.py
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 run.log reader.json > artifacts.sha256
echo FDM_GROUP434_L9_READER_AND_STEP_VERIFIED > COMPLETE
