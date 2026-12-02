#!/bin/bash
#SBATCH --job-name=rar-g434-music-replay
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_music_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_music_replay_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
music_repo=$project/build/lagmusic_rar_camb_thread_local_20261202
base=/gpfs/kjhan/RAR_QUMOND
archived=$base/initial_conditions/lcdm_g434_multifluid_l12_1594575
root=$base/initial_conditions/lcdm_g434_music_replay_${SLURM_JOB_ID:?}
rar_rev=${1:?Pass the committed full RAR Git revision}
music_rev=2da3622cdcfd5840b40bb9b05ef67f1ccffb566f
tool=provenance/tools/lcdm_g434_music_replay
gsl=/home/kjhan/miniconda3
fftw=/home/kjhan/local
mpi=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin
budget_bytes=$((96*1024**3))
minimum_free_bytes=$((128*1024**3))

test "$(git -C "$repo" rev-parse "$rar_rev^{commit}")" = "$rar_rev"
cmp -s "$0" <(git -C "$repo" show "$rar_rev:$tool.sbatch")
test "$(git -C "$music_repo" rev-parse "$music_rev^{commit}")" = "$music_rev"
test -f "$archived/COMPLETE"
test -x "$mpi/mpiicpx"
free_bytes=$(df -B1 "$base" | awk 'END {print $4}')
test "$free_bytes" -ge "$minimum_free_bytes"
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
mkdir -p "$root/anchor/200" "$root/anchor/g434"
cp "$0" "$root/job.sbatch"
git -C "$repo" show "$rar_rev:$tool.py" > "$root/compare_fields.py"
printf '%s\n' "$rar_rev" > "$root/rar_revision.txt"
printf '%s\n' "$music_rev" > "$root/music_revision.txt"
printf 'purpose=repeat_group434_transfer_interpolation_with_fixed_white_noise\nRAMSES_evolution=none\nRAMSES_snapshots=0\n' > "$root/storage_policy.txt"
printf 'GRAFIC_products=old_four,fixed_four,fixed_one; z=49; L8-L12\nexpected_bytes=43000000000\nreserved_bytes=%s\nfree_before_bytes=%s\n' \
    "$budget_bytes" "$free_bytes" >> "$root/storage_policy.txt"

git -C "$repo" show "$rar_rev:provenance/results/lcdm_g434_multifluid_l12_1594575/original_artifacts.sha256" > "$root/original_artifacts.sha256"
awk '$2 ~ /^\.\/ics\/level_0(08|09|10|11|12)\/ic_(deltab|pvar_00001|refmap|vel[bc][xyz]|posc[xyz])$/ ||
     $2 ~ /^\.\/g434\/wnoise_00(08|09|10|11|12)\.bin$/ ||
     $2 == "./MUSIC" || $2 == "./g434/music.conf" || $2 == "./g434/points.txt" ||
     $2 == "./200/settings.json" || $2 == "./200/transfer_z49.dat" {print}' \
    "$root/original_artifacts.sha256" > "$root/selected_inputs.sha256"
test "$(wc -l < "$root/selected_inputs.sha256")" -eq 70
(cd "$archived" && sha256sum -c "$root/selected_inputs.sha256" --status)

cp -p --reflink=auto "$archived/MUSIC" "$root/anchor/"
cp -p --reflink=auto "$archived/200/"{transfer_z49.dat,settings.json} "$root/anchor/200/"
cp -p --reflink=auto "$archived/g434/"{music.conf,points.txt,wnoise_00{08,09,10,11,12}.bin} "$root/anchor/g434/"
chmod a-w "$root/anchor/MUSIC" "$root/anchor/200/"* "$root/anchor/g434/"*
awk '$2 !~ /^\.\/ics\//' "$root/selected_inputs.sha256" > "$root/anchor_inputs.sha256"
(cd "$root/anchor" && sha256sum -c "$root/anchor_inputs.sha256" --status)

export PATH="$mpi:$gsl/bin:$PATH"
export LD_LIBRARY_PATH="$fftw/hdf5/lib:$fftw/lib:$gsl/lib:${LD_LIBRARY_PATH:-}"
export PKG_CONFIG_PATH="$fftw/lib/pkgconfig:$gsl/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
git clone -q --no-hardlinks --no-checkout "$music_repo" "$root/source"
git -C "$root/source" checkout -q --detach "$music_rev"
cmake -S "$root/source" -B "$root/build" \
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
    -DGSL_CBLAS_LIBRARY="$gsl/lib/libgslcblas.so" > "$root/configure.log" 2>&1
cmake --build "$root/build" --parallel "$SLURM_CPUS_PER_TASK" > "$root/build.log" 2>&1
test -x "$root/build/MUSIC"
sha256sum "$root/anchor/MUSIC" "$root/build/MUSIC" > "$root/binaries.sha256"
ldd "$root/build/MUSIC" > "$root/fixed_binary.ldd"

generate() {
    local label=$1 binary=$2 threads=$3
    local run="$root/$label"
    mkdir -p "$run/g434"
    ln -s "$root/anchor/200" "$run/200"
    for input in "$root/anchor/g434/points.txt" "$root/anchor/g434"/wnoise_*.bin; do
        ln -s "$input" "$run/g434/"
    done
    sed '/^\[random\]$/a restart = yes' "$root/anchor/g434/music.conf" > "$run/g434/music.conf"
    test "$(grep -c '^restart = yes$' "$run/g434/music.conf")" -eq 1
    cmp -s "$root/anchor/g434/music.conf" <(sed '/^restart = yes$/d' "$run/g434/music.conf")
    printf '%s\n' "$run/g434/music.conf" >> "$root/effective_configs.txt"
    (
        cd "$run/g434"
        OMP_NUM_THREADS="$threads" OMP_THREAD_LIMIT="$threads" \
            srun --mpi=pmi2 --cpu-bind=cores --ntasks=1 --cpus-per-task="$threads" \
            "$binary" music.conf > "$run/music.log" 2>&1
    )
    if grep -Eiq 'ERROR:|FATAL|invalid conversion|conversion of .nan. failed|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' "$run/music.log"; then
        return 1
    fi
    test "$(grep -c "Density calculation took .* with $threads threads" "$run/music.log")" -ge 4
    grep -Eq 'Domain will be shifted by \(\s*-50,\s*119,\s*10\)' "$run/music.log"
    test -d "$run/ics/level_012"
    test "$(du -sb "$root" | cut -f1)" -le "$budget_bytes"
}

generate old_four "$root/anchor/MUSIC" 4
generate fixed_four "$root/build/MUSIC" 4
generate fixed_one "$root/build/MUSIC" 1
(cd "$root/anchor" && sha256sum -c "$root/anchor_inputs.sha256" --status)

export OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH "$gsl/bin/python3" "$root/compare_fields.py" \
    "$archived" "$root/old_four" "$root/fixed_four" "$root/fixed_one" "$root/field_differences.json"
printf 'actual_bytes_before_manifest=%s\n' "$(du -sb "$root" | cut -f1)" >> "$root/storage_policy.txt"
(
    cd "$root"
    find anchor old_four fixed_four fixed_one -type f -print0 | sort -z | xargs -0 sha256sum > artifacts.sha256
    sha256sum job.sbatch compare_fields.py rar_revision.txt music_revision.txt \
        storage_policy.txt original_artifacts.sha256 selected_inputs.sha256 anchor_inputs.sha256 \
        binaries.sha256 configure.log build.log fixed_binary.ldd effective_configs.txt \
        field_differences.json build/MUSIC >> artifacts.sha256
)
printf 'generation=complete\ncomparison=complete\nRAMSES_evolution=none\n' > "$root/COMPLETE"
