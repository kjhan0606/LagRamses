#!/bin/bash
#SBATCH --job-name=rar-g451-music-stencil
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_music_stencil_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_music_stencil_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
music_repo=/home/kjhan/BackUP/rar/build/lagmusic_g451_smoother_fb3_20261231
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
music_rev=$2
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ && $music_rev =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_music_stencil_check.sbatch")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
baseline=fb3cd8c1a888c1841f1764438cab5b0547f3bdee
git -C "$music_repo" merge-base --is-ancestor "$baseline" "$music_rev"
original=$base/initial_conditions/qumond_g434_zoom_ic_1762920/build/MUSIC
printf '841e891a916df55b1bec52d1ac3789f7384288bb23987185d7a665089052819f  %s\n' "$original" |
    sha256sum --strict --status -c -
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 2147483648
out=$base/analysis/g451_music_stencil_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$music_rev" >music_revision.txt
echo 'Bounded multigrid replay of zoom fields. No RAMSES evolution, snapshots or backups.' >policy.txt
mkdir source
git -C "$music_repo" archive "$music_rev" | tar -xf - -C source
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
gsl=/home/kjhan/miniconda3
fftw=/home/kjhan/local
mpi=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin
export PATH="$mpi:$gsl/bin:$PATH"
export LD_LIBRARY_PATH="$fftw/hdf5/lib:$fftw/lib:$gsl/lib:${LD_LIBRARY_PATH:-}"
export PKG_CONFIG_PATH="$fftw/lib/pkgconfig:$gsl/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_PROC_BIND=close OMP_PLACES=cores
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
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
    -DGSL_CBLAS_LIBRARY="$gsl/lib/libgslcblas.so" >configure.log 2>&1
cmake --build build --parallel "$SLURM_CPUS_PER_TASK" >build.log 2>&1
sha256sum "$original" build/MUSIC >binaries.sha256
sha256sum --strict --status -c binaries.sha256
"$gsl/bin/python" -sB source/tests/test_high_order_smoother.py "$original" build/MUSIC replay >test.log 2>&1
sha256sum --strict --status -c binaries.sha256
sha256sum job.sbatch revision.txt music_revision.txt policy.txt configure.log build.log binaries.sha256 \
    test.log replay/comparison.json replay/*.log >artifacts.sha256
echo G451_MUSIC_STENCIL_VERIFIED >COMPLETE
