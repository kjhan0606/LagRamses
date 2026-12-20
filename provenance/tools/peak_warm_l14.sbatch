#!/bin/bash
#SBATCH --job-name=rar-warm-l14
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=20G
#SBATCH --time=08:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_warm_l14_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_warm_l14_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/peak_warm_l14.sbatch)
root=$base/runs/peak_warm_l14_$SLURM_JOB_ID
cd "$root"
test "$(realpath .)" = "$root"
grep -Fxq "$rev" revision.txt
grep -Fxq "$SLURM_JOB_ID" AUDITED
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
sha256sum --strict --status -c staged.sha256
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 4294967296
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
build=$base/builds/peak_warm_build_1797546
prior=$base/runs/peak_calibrated_segment_1789254
(cd "$build"
 grep -Fxq WARM_BUILD_VERIFIED COMPLETE
 grep -Fxq 20d6facaaefe1d4a48ae25416b4619f9fdad069a revision.txt
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cmp "$build/candidate.f90" <(show patch/lagRamses/qumond_composite_runtime.f90)
cmp "$build/job.sbatch" <(show provenance/tools/peak_warm_build.sbatch)
echo '0c10cc2e094f1d2525f79e4ffb9cdc64ae294d854a86a31ac6c683d0deb8fe2e  reference.log' | sha256sum --strict --status -c -
cmp reference.log <(head -14780 "$base/runs/peak_q320_1789313/rank_0.log")
show provenance/tools/peak_q320_route.py >route.py
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB route.py 1789254 160 >q_route.txt
grep -q "^$prior 00002 " q_route.txt
cmp "$prior/ramses_final3d" "$base/builds/peak_dual_birth_1776581/source/bin/ramses_final3d"
sed -e 's/^ nrestart=1$/ nrestart=2/' -e 's/^ nstepmax=161$/ nstepmax=192/' -e 's/^ foutput=160$/ foutput=1000000000/' "$prior/effective.nml" |cmp - effective.nml
cp "$build/ramses_final3d" .
show provenance/tools/peak_warm_l14.py >task.py
for name in ic{8..14} ssp output_00002;do ln -s "$prior/$name" .;done
echo "$root/effective.nml. L14 gas evolution using remapped initial guesses after mesh changes. Cold reference 1789313. Restart 2, nstepmax=192 noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. No snapshots or backups. 4 GiB allowance, free bytes $free" >policy.txt
sha256sum job.sbatch revision.txt staged.sha256 policy.txt *.py effective.nml reference.log ramses_final3d q_route.* ssp/* "$prior"/{artifacts,full}.sha256 "$build/artifacts.sha256" >inputs.sha256
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.0425 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0001220703125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.0001220703125
export RAR_HDF5_PRESERVE_HILBERT=1 RAR_QUMOND_SECANT_GUESS=1 RAR_QUMOND_REGRID_GUESS=1
srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null >launcher.log 2>&1
show provenance/tools/astra_check_cooling_logs.sh | bash -s -- . "$SLURM_NTASKS"
if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' rank_*.log;then exit 1;fi
shopt -s nullglob
dirs=(output_* backup_*)
test "${#dirs[@]}" = 1
test -L output_00002
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB task.py >comparison.json
sha256sum --strict --status -c inputs.sha256
(cd "$prior";sha256sum --strict --status -c full.sha256)
sha256sum rank_*.log reference.log >logs.sha256
sha256sum inputs.sha256 revision.txt effective.nml job.sbatch task.py comparison.json q_route.json logs.sha256 policy.txt >artifacts.sha256
echo L14_WARM_VERIFIED >COMPLETE
