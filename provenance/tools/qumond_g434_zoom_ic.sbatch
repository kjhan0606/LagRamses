#!/bin/bash
#SBATCH --job-name=rar-q-g434-z99
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=02:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_zoom_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_zoom_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
music_repo=$project/build/lagmusic_rar_camb_thread_local_20261202
base=/gpfs/kjhan/RAR_QUMOND
lcdm=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
revision=$1
music_revision=$2
build_parent_id=${3:-}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
test "$(git -C "$music_repo" rev-parse --verify "$music_revision^{commit}")" = "$music_revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_g434_zoom_ic.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 12884901888
out=$base/initial_conditions/qumond_g434_zoom_ic_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
printf '%s\n' "$music_revision" > music_revision.txt
printf 'Matched baryon-only GRAFIC seed for Group 434 at redshift 99. L8 phase and normalization check before L8-L12 zoom. Existing white-noise files are read by link. Approximately 4 GiB of GRAFIC files and build files under an 8 GiB total budget. Available bytes %s. RAMSES steps, snapshots and backups all zero.\n' "$free" > output_policy.txt
artifacts="$lcdm/artifacts.sha256"
grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE "$lcdm/COMPLETE"
awk '$2 ~ /^ics\/level_0(08|09|10|11|12)\/ic_refmap$/ ||
     $2 ~ /^g434\/(music.conf|music.conf_log.txt|points.txt)$/ || $2 == "music.log" {print}' \
    "$artifacts" > lcdm_reference.sha256
test "$(wc -l < lcdm_reference.sha256)" -eq 9
cp "$lcdm/reference_noise.sha256" lcdm_noise.sha256
test "$(wc -l < lcdm_noise.sha256)" -eq 5
(cd "$lcdm"; sha256sum --status -c "$out/lcdm_reference.sha256" "$out/lcdm_noise.sha256")
mkdir transfer
git -C "$repo" archive "$revision:provenance/results/qumond_z99_initial_1758428" | tar xf - -C transfer
(cd transfer; sha256sum --status -c local.sha256)
for name in qumond_g434_zoom_ic qumond_noise_replay qumond_parent_spectra lcdm_g434_music_replay; do
    git -C "$repo" show "$revision:provenance/tools/$name.py" > "$name.py"
done
gsl=/home/kjhan/miniconda3
fftw=/home/kjhan/local
mpi=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin
export PATH="$mpi:$gsl/bin:$PATH"
export LD_LIBRARY_PATH="$fftw/hdf5/lib:$fftw/lib:$gsl/lib:${LD_LIBRARY_PATH:-}"
export PKG_CONFIG_PATH="$fftw/lib/pkgconfig:$gsl/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
python=$gsl/bin/python
if [[ -n "$build_parent_id" ]]; then
    [[ "$build_parent_id" =~ ^[1-9][0-9]*$ ]]
    build_parent="$base/initial_conditions/qumond_g434_zoom_ic_$build_parent_id"
    grep -Fxq "$music_revision" "$build_parent/music_revision.txt"
    (cd "$build_parent"; sha256sum --status -c inputs.sha256)
    sha256sum "$build_parent/inputs.sha256" > reused_build.sha256
    mkdir build
    cp "$build_parent/build/MUSIC" build/
    cmp build/MUSIC "$build_parent/build/MUSIC"
else
    git clone -q --no-hardlinks --no-checkout "$music_repo" source
    git -C source checkout -q --detach "$music_revision"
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
fi
test -x build/MUSIC
env -u LD_LIBRARY_PATH "$python" -Bs qumond_g434_zoom_ic.py prepare "$out" --lcdm "$lcdm" \
    --transfer "$out/transfer/fine_tighter"
printf '%s\n' "$out"/{unigrid,zoom}/g434/music.conf > effective_inputs.txt
sha256sum job.sbatch revision.txt music_revision.txt output_policy.txt effective_inputs.txt \
    *.py build/MUSIC transfer_z99.dat normalization.json transfer/local.sha256 lcdm_{reference,noise}.sha256 \
    {unigrid,zoom}/g434/music.conf > inputs.sha256
for mode in unigrid zoom; do
    (cd "$mode/g434"
     srun --mpi=pmi2 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=cores "$out/build/MUSIC" music.conf > ../music.log 2>&1)
    if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' "$mode/music.log"; then
        echo "lagMUSIC reported an error in $mode" >&2
        exit 1
    fi
    env -u LD_LIBRARY_PATH "$python" -Bs qumond_g434_zoom_ic.py "$mode" "$out" --lcdm "$lcdm" | tee "$mode.json"
    test "$(du -sb "$out" | cut -f1)" -lt 8589934592
    if [[ $mode == unigrid ]]; then
        sha256sum unigrid.json unigrid/music.log unigrid/g434/music.conf_log.txt unigrid/ics/level_008/ic_* > unigrid.sha256
        echo UNIGRID_SIGNED_FIELDS_VERIFIED > UNIGRID_COMPLETE
    fi
done
(cd "$lcdm"; sha256sum --status -c "$out/lcdm_reference.sha256" "$out/lcdm_noise.sha256")
(cd transfer; sha256sum --status -c local.sha256)
sha256sum --status -c inputs.sha256 unigrid.sha256
if [[ -n "$build_parent_id" ]]; then sha256sum --status -c reused_build.sha256; fi
sha256sum inputs.sha256 UNIGRID_COMPLETE unigrid.sha256 zoom.json zoom/music.log zoom/g434/music.conf_log.txt \
    zoom/ics/level_*/ic_* > artifacts.sha256
echo GROUP434_Z99_BARYON_DIAGNOSTIC_IC_VERIFIED > COMPLETE
