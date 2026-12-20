#!/bin/bash
#SBATCH --job-name=rar-face-m-pair
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_face_moment_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_face_moment_pair_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/rar_face_moment_pair.sbatch)
root=$2
[[ $root =~ ^/gpfs/kjhan/RAR_QUMOND/runs/rar_face_moment_pair_[a-zA-Z0-9]{8}$ ]]
cd "$root"
test "$(realpath .)" = "$root"
echo 'f331ef9d75058d3bfbbee3b6537946de8a5b2c066fab7303eab276cc5972b646  staged.sha256'|sha256sum --strict --status -c -
mkdir claimed
echo "$rev" > revision.txt
echo "$SLURM_JOB_ID" >jobid.txt
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
sha256sum --strict --status -c staged.sha256
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 8589934592
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
build=$base/builds/rar_face_moment_build_1798287
ref=$base/runs/qumond_mpi_stellar_1763138
(cd "$build";grep -Fxq FACE_MOMENT_BUILD_VERIFIED COMPLETE
 grep -Fxq fb67198571bfe83ad4931265332c2e48b2763bb6 revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
echo "b253491a09a03cd5f2e4fe6dd5fae4346933c34fc5d61017b725d71fe6b141c9  $build/artifacts.sha256"|sha256sum --strict --status -c -
cmp "$build/rar_annuli.inc" <(show provenance/tools/rar_annuli.inc)
cmp "$build/runtime.orig" <(show patch/lagRamses/qumond_composite_runtime.f90)
cmp "$build/godunov.orig" <(show patch/cuRamses/godunov_fine.kjhan.f90)
for f in rar_face_capture.inc rar_face_moment.inc;do cmp "$build/$f" <(show "provenance/tools/$f");done
cp "$build/ramses_final3d" .
(cd "$ref";grep -Fxq RAR_QUMOND_MPI_STELLAR_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256
 sha256sum ic{3,4,5}/* ranks_4/ssp/*) >fixture.sha256
echo '305fff303be25db65c6ee500b0acdf4165353a2e42a1c7b56168d642022e50b9  fixture.sha256' |sha256sum --strict --status -c -
ln -s "$ref"/ic{3,4,5} "$ref"/ranks_4/ssp .
echo "Paired force diagnostic at z=49 with gas, star formation, cooling, UV heating, metals and stellar feedback. No CDM, sinks, dust or RT. Free bytes $free" >policy.txt
for case in qumond newton; do
    echo "$root/$case/effective.nml nstepmax=8 noutput=1 future aout=1.1 tout=1e100 foutput=fbackup=1e9" >>policy.txt
done
echo "No dumps or backups (0 bytes). No per-cell exports. Expect under 100 MiB including binary and logs." >>policy.txt
sha256sum job.sbatch revision.txt ramses_final3d staged.sha256 fixture.sha256 policy.txt {qumond,newton}/{effective.nml,rar_windows.in} "$build/artifacts.sha256" >inputs.sha256
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.02 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_SECANT_GUESS=1 RAR_QUMOND_MPI_FFT=1
export RAR_QUMOND_COMPOSITE_EXPORT=0 RAR_QUMOND_GRAVITY_KICKS=0 RAR_COOLING_COMMIT_LEDGER=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 PHASE0_STELLAR_ENRICHMENT=1
export RAR_COOLING_FRW_INTEGRAL=1 RAR_QUMOND_REGRID_GUESS=1
export PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
for case in qumond newton;do
    cd "$root/$case"
    srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null >launcher.log 2>&1
    grep -q 'Run completed' rank_0.log
    if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' rank_*.log;then exit 1;fi
    grep -h '^RAR_ANNULUS_V1' rank_0.log >windows.txt
    test "$(wc -l <windows.txt)" -eq 192
    grep -h '^RAR_FACE_MOMENT_V1' rank_0.log >moments.txt
    test "$(wc -l <moments.txt)" -eq 48
    shopt -s nullglob
    files=(output_* backup_* composite_* gravity_kicks_* gas_regrid_*)
    test "${#files[@]}" = 0
    cd "$root"
done
sha256sum --strict --status -c inputs.sha256
(cd "$ref";sha256sum --strict --status -c "$root/fixture.sha256")
sha256sum {qumond,newton}/{rank_*.log,launcher.log} >fields.sha256
sha256sum revision.txt inputs.sha256 fixture.sha256 staged.sha256 fields.sha256 policy.txt job.sbatch {qumond,newton}/{effective.nml,rar_windows.in,windows.txt,moments.txt} >artifacts.sha256
echo FACE_MOMENT_PAIR_FINISHED >COMPLETE
