#!/bin/bash
#SBATCH --job-name=rar-zoom-float-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_ic_precision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_ic_precision_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_ic_precision.sbatch)
initial=$base/initial_conditions
parent=$initial/qumond_g434_zoom_ic_1762884
seed=$initial/g451_seed_pair_1801685
music_rev=fb3cd8c1a888c1841f1764438cab5b0547f3bdee
double=$initial/qumond_g434_zoom_ic_1762920/build/MUSIC
(cd "$seed"; grep -Fxq G451_SHARED_NOISE_Z99_PAIR_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp "$double" "$parent/build/MUSIC"
[[ $(cat "$parent/music_revision.txt") == "$music_rev" ]]
out=$base/analysis/zoom_ic_precision_$SLURM_JOB_ID
free=$(df -B1 --output=avail "$base" | tail -1)
((free > 16*1024**3))
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$music_rev" >music_revision.txt
echo "Two precisions, two models, L8-L9 at z=99, 25 comoving Mpc/h. Initial fields only. No RAMSES restart, evolution, snapshots or backups. Working budget 12 GiB; free $free bytes." >policy.txt
for script in zoom_ic_precision lcdm_g434_music_replay;do show "tools/$script.py" >"$script.py";done
mkdir source
git -C "$parent/source" archive "$music_rev" | tar xf - -C source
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
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONOPTIMIZE
cmake -S source -B build \
    -DCMAKE_CXX_COMPILER="$mpi/mpiicpx" -DCMAKE_C_COMPILER="$mpi/mpiicx" \
    -DMUSIC_ENABLE_MPI=ON -DMUSIC_ENABLE_SINGLE_PRECISION=ON -DCMAKE_DISABLE_FIND_PACKAGE_HDF5=TRUE \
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
grep -Fq 'MUSIC_ENABLE_SINGLE_PRECISION:BOOL=ON' build/CMakeCache.txt
for precision in double single; do
    bin=$double
    [[ $precision == double ]] || bin=$out/build/MUSIC
    for model in l q; do
        dir=$out/$precision/$model
        mkdir -p "$dir"
        conf=$seed/$model/music.conf
        grep -Fxq 'levelmax = 12' "$conf"
        sed 's/^levelmax = 12$/levelmax = 9/' "$conf" >"$dir/music.conf"
        if [[ $model == q ]]; then
            for level in 0008 0009; do ln -s "$out/$precision/l/wnoise_$level.bin" "$dir/wnoise_$level.bin"; done
        fi
        (cd "$dir"; srun -n1 -c1 --mpi=pmi2 --cpu-bind=cores "$bin" music.conf >music.log 2>&1)
        grep -Fiq "compiled for $precision precision" "$dir/music.conf_log.txt"
    done
done
env -u LD_LIBRARY_PATH "$gsl/bin/python" -sB zoom_ic_precision.py
sha256sum "$seed/inputs.sha256" "$double" build/MUSIC build/CMakeCache.txt {single,double}/{l,q}/music.conf *.py >inputs.sha256
sha256sum {single,double}/{l,q}/ics/level_*/ic_* >fields.sha256
sha256sum comparison.json fields.sha256 inputs.sha256 music_revision.txt revision.txt job.sbatch policy.txt >artifacts.sha256
echo TWO_PRECISION_ZOOM_FIELDS_MEASURED >COMPLETE
