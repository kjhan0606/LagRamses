#!/bin/bash
#SBATCH --job-name=rar-g451-music-thread-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=01:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_music_threads_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_music_threads_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=${2:-threaded}
[[ $# -ge 1 && $# -le 2 && $rev =~ ^[a-f0-9]{40}$ && $mode =~ ^(threaded|serial-poisson)$ &&
   $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK =~ ^[1-9][0-9]*$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_music_threads.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
reference=$base/initial_conditions/g451_seed_pair_1801685
music=$base/initial_conditions/qumond_g434_zoom_ic_1762920/build/MUSIC
(cd "$reference"
 grep -Fxq G451_SHARED_NOISE_Z99_PAIR_VERIFIED COMPLETE
 grep -Fxq 45585f57d43bd9241b86ff160297d0ec5c10f1e8 revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 fields.sha256
 grep -Fq "  $music" inputs.sha256
 cd l; sha256sum --strict --status -c ../noise.sha256)
budget=$((64*1024**3))
free=$(df -B1 --output=avail "$base" | tail -1)
((free > 2*budget))
out=$base/analysis/g451_music_threads_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir l q
for m in l q; do cp "$reference/$m/music.conf" "$m"; done
cp "$reference/points.txt" .
for name in g451_music_threads g451_noise_prefix lcdm_g434_music_replay zoom_target_grids \
            dwarf_zoom_regions dwarf_enclosure rar_dwarf_rank; do
    show "tools/$name.py" >"$name.py"
done
sha256sum "$reference/artifacts.sha256" "$music" >parents.sha256
printf '%s\n' "G451 L12 replay with $SLURM_CPUS_PER_TASK OpenMP threads, $mode." \
    "No RAMSES evolution, snapshots or backups. Allowance $budget bytes. Free bytes $free." \
    "Effective inputs $out/l/music.conf and $out/q/music.conf." >policy.txt
cat policy.txt
sha256sum job.sbatch revision.txt policy.txt parents.sha256 *.py points.txt {l,q}/music.conf >inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_THREAD_LIMIT=$SLURM_CPUS_PER_TASK
export OMP_DYNAMIC=FALSE OMP_PLACES=cores OMP_PROC_BIND=close
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
python=/home/kjhan/miniconda3/bin/python
extra=()
if [[ $mode == serial-poisson ]]; then
    parent=$base/initial_conditions/qumond_g434_zoom_ic_1762884
    musicrev=fb3cd8c1a888c1841f1764438cab5b0547f3bdee
    test "$(git -C "$parent/source" rev-parse HEAD)" = "$musicrev"
    git -C "$parent/source" diff --quiet "$musicrev" -- src
    cmp "$music" "$parent/build/MUSIC"
    show tools/g451_music_serial_poisson.py >g451_music_serial_poisson.py
    gcc_dir=/opt/ohpc/pub/compiler/gcc/13.2.0/bin
    test "$("$gcc_dir/gcc" -dumpfullversion)" = 13.2.0
    printf 'Archived GCC toolchain %s\n' "$gcc_dir" >relink.log
    PATH="$gcc_dir:$PATH" "$python" -sB g451_music_serial_poisson.py "$parent" >>relink.log 2>&1 ||
        { cat relink.log >&2; exit 1; }
    (diff -u "$parent/source/src/poisson.cc" poisson.cc || test "$?" = 1) >serial_poisson.diff
    music=$out/MUSIC_serial_poisson
    extra=(g451_music_serial_poisson.py MUSIC_serial_poisson serial_poisson.diff relink.log)
    sha256sum "${extra[@]}" >>inputs.sha256
fi
for m in l q; do
    if [[ $m == q ]]; then
        for level in {0008,0009,0010,0011,0012}; do
            ln -s "$out/l/wnoise_$level.bin" "q/wnoise_$level.bin"
        done
        (cd q; sha256sum --strict --status -c ../noise.sha256)
    fi
    start=$SECONDS
    (cd "$m"; srun --mpi=pmi2 --cpu-bind=cores --cpus-per-task="$SLURM_CPUS_PER_TASK" \
          "$music" music.conf >music.log 2>&1)
    printf '%s\t%s\n' "$m" "$((SECONDS - start))" >>elapsed.tsv
    grep -Fq "Running with a maximum of $OMP_NUM_THREADS OpenMP threads" "$m/music.conf_log.txt"
    if [[ $mode == serial-poisson ]]; then
        grep -Eq "Density calculation took [0-9.]+s with $OMP_NUM_THREADS threads" "$m/music.log"
        grep -Eq 'Poisson solver took [0-9.]+s with 1 threads' "$m/music.log"
    fi
    if [[ $m == l ]]; then
        (cd l; sha256sum wnoise_{0008,0009,0010,0011,0012}.bin) >noise.sha256
    fi
done
(cd q; sha256sum --strict --status -c ../noise.sha256)
(( $(du -sb . | cut -f1) <= budget ))
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB g451_music_threads.py "$reference" >comparison.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum l/ics/level_*/ic_* q/ics/level_*/ic_* >fields.sha256
# Remove only the regenerated raw fields after their comparison and hashing.
while read -r _ field; do
    [[ $field =~ ^[lq]/ics/level_0(08|09|10|11|12)/ic_[a-z0-9_]+$ && -f $field && ! -L $field ]]
    rm -- "$field"
done <fields.sha256
rm -- {l,q}/wnoise_{0008,0009,0010,0011,0012}.bin
sha256sum job.sbatch revision.txt policy.txt parents.sha256 inputs.sha256 elapsed.tsv \
    comparison.json fields.sha256 noise.sha256 {l,q}/music{.log,.conf_log.txt} "${extra[@]}" >artifacts.sha256
echo G451_MUSIC_THREADS_VERIFIED >COMPLETE
