#!/bin/bash
#SBATCH --job-name=rar-music-tier
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=20G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_build_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17 cmake
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
music_repo=/home/kjhan/BackUP/rar/build/lagmusic_rar_camb_thread_local_20261202
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
music_revision=$2
[[ $revision =~ ^[0-9a-f]{40}$ && $music_revision =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/peak_tier_build.sbatch")
out=$base/builds/peak_tier_build_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$revision" >revision.txt
echo "$music_revision" >music_revision.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 4294967296
echo 'Build and parse tests. No generation, simulation or dumps. 2 GiB allowance.' >policy.txt
gsl=/home/kjhan/miniconda3
fftw=/home/kjhan/local
mpi=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin
export PATH="$mpi:$gsl/bin:$PATH"
export LD_LIBRARY_PATH="$fftw/hdf5/lib:$fftw/lib:$gsl/lib:${LD_LIBRARY_PATH:-}"
export PKG_CONFIG_PATH="$fftw/lib/pkgconfig:$gsl/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
mkdir source
git -C "$music_repo" archive "$music_revision" |tar xf - -C source
"$mpi/mpiicpx" -std=c++17 -Isource/src source/tests/ellipsoid_padding.cc source/src/log.cc -o check >parser.log 2>&1
./check >check.log 2>&1
grep -Fxq ELLIPSOID_PADDING_OK check.log
    cmake -S source -B build \
    -DCMAKE_CXX_COMPILER="$mpi/mpiicpx" -DCMAKE_C_COMPILER="$mpi/mpiicx" \
    -DMUSIC_ENABLE_MPI=ON -DMUSIC_ENABLE_SINGLE_PRECISION=OFF -DCMAKE_DISABLE_FIND_PACKAGE_HDF5=TRUE \
    -DFFTW3_INCLUDE_DIR="$fftw/include" -DFFTW3_MPI_INCLUDE_DIR="$fftw/include" \
    -DFFTW3_DOUBLE_MPI_LIBRARY="$fftw/lib/libfftw3_mpi.a" \
    -DFFTW3_DOUBLE_OPENMP_LIBRARY="$fftw/lib/libfftw3_omp.a" \
    -DFFTW3_DOUBLE_SERIAL_LIBRARY="$fftw/lib/libfftw3.a" \
    -DFFTW3_SINGLE_MPI_LIBRARY="$fftw/lib/libfftw3f_mpi.a" \
    -DFFTW3_SINGLE_OPENMP_LIBRARY="$fftw/lib/libfftw3f_omp.a" \
    -DFFTW3_SINGLE_SERIAL_LIBRARY="$fftw/lib/libfftw3f.a" \
    -DGSL_INCLUDE_DIR="$gsl/include" -DGSL_LIBRARY="$gsl/lib/libgsl.so" \
        -DGSL_CBLAS_LIBRARY="$gsl/lib/libgslcblas.so" > configure.log 2>&1
    cmake --build build --parallel "$SLURM_CPUS_PER_TASK" > build.log 2>&1
test -x build/MUSIC
sha256sum build/MUSIC >products.sha256
sha256sum job.sbatch revision.txt music_revision.txt policy.txt products.sha256 check.log >artifacts.sha256
echo TIER_BUILD_VERIFIED >COMPLETE
