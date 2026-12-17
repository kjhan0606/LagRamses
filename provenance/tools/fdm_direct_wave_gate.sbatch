#!/bin/bash
#SBATCH --job-name=rar-fdm-direct-gate
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --array=1-2
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_direct_wave_gate_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_direct_wave_gate_%A_%a.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
build=$base/builds/bimond_rational_${2:?build job}
tool=provenance/tools/fdm_direct_wave_gate
ranks=${SLURM_ARRAY_TASK_ID:?}
[[ "$ranks" == 1 || "$ranks" == 2 ]]
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum --strict --status -c payload.sha256)
binary_revision=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
git -C "$repo" diff --quiet "$binary_revision" "$rev" -- patch/cuRamses/rho_ana.kjhan.f90 patch/lagRamses/{amr_parameters.jaehyun,fdm_step,read_params.jaehyun}.f90
root=$base/runs/fdm_direct_wave_gate_${SLURM_ARRAY_JOB_ID:?}_$ranks
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{fdm_direct_wave_gate,ddo154_live_qumond_seed,analyze_qumond_spherical_reference}.py |tar xf -
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" prepare
for line in cosmo=.false. hydro=.true. pic=.false. poisson=.true. use_fdm=.true. fdm_direct_wave_ic=.true. fdm_use_hjm=.false. use_mond=.false. gravity_type=-7 levelmin=5 levelmax=5 nstepmax=1 noutput=2 aout=1.1,1.1 tout=0.,1.0d100 foutput=1 fbackup=1000000000 cooling=.false. metal=.false. t_star=0.; do
    grep -Fxq " $line" effective.nml
done
printf '%s\n' "Uniform 32 cubed direct wave and gas seed with tabulated halo and stars; $ranks ranks." \
    "Two HDF5 dumps (initial t=0, first accepted step), estimated 8 MiB each and cap 32 MiB each. No backups." \
    "noutput=2, aout=1.1,1.1, tout=0,1e100, foutput=1, fbackup=1e9, effective=$root/effective.nml" > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt effective.nml output_policy.txt ic/* *_code.dat provenance/tools/*.py "$build/ramses_final3d" > inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
for key in ${!RAR_@}; do unset "$key"; done
export RAR_FDM_CLOCK=1
srun --mpi=pmi2 --ntasks="$ranks" --cpu-bind=cores "$build/ramses_final3d" effective.nml > run.log 2>&1
for marker in 'Run completed' 'FFT direct solve DONE' 'RAR_FDM_DIRECT_WAVE_IC_V1'; do grep -Fq "$marker" run.log; done
if grep -Eiq 'ERROR:|FATAL:|Aborting|failed to converge|NaN/Inf detected|FDM WARNING' run.log; then exit 1; fi
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_[0-9]*)
test "${#outputs[@]}" = 2
test "${#backups[@]}" = 0
for n in 00001 00002; do
    test -f output_$n/COMPLETE
    test "$(stat -c %s output_$n/data_$n.h5)" -le 33554432
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" verify
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 run.log verified.json output_*/{COMPLETE,data_*.h5,info_*.txt} > artifacts.sha256
echo FDM_DIRECT_WAVE_GATE_VERIFIED > COMPLETE
