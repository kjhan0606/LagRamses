#!/bin/bash
#SBATCH --job-name=rar-g451-l13-phase-prefix
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_noise_prefix_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_noise_prefix_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_noise_prefix.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
parent=$base/initial_conditions/qumond_g434_zoom_ic_1762884
seed=$base/initial_conditions/g451_seed_pair_1801685
inputs=$base/analysis/g451_l13_geometry_1911342
musicrev=fb3cd8c1a888c1841f1764438cab5b0547f3bdee
test "$(git -C "$parent/source" rev-parse HEAD)" = "$musicrev"
git -C "$parent/source" diff --quiet "$musicrev" -- src
(cd "$inputs"; grep -Fxq G451_L13_GEOMETRY_VERIFIED COMPLETE
 cmp artifacts.sha256 <(show results/g451_l13_geometry_1911342/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 parents.sha256)
(cd "$seed"; grep -Fxq G451_SHARED_NOISE_Z99_PAIR_VERIFIED COMPLETE
 grep -F '  noise.sha256' artifacts.sha256 | sha256sum --strict --status -c -
 cd l; sha256sum --strict --status -c ../noise.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 32*1024**3 ))
out=$base/analysis/g451_noise_prefix_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$musicrev" >music_revision.txt
mkdir reference candidate
cp "$seed/l/music.conf" reference/
cp "$inputs/l/music.conf" candidate/
cmp reference/music.conf "$inputs/l/base.conf"
free_note="Phase comparison through L12 on the candidate L13 geometry. 16 GiB buffer for temporary noise files. Free bytes $free. Zero GRAFIC fields, RAMSES dumps or backups."
printf '%s\n' "$free_note" >policy.txt
for name in g451_noise_prefix zoom_target_grids dwarf_zoom_regions dwarf_enclosure rar_dwarf_rank; do
    show "tools/$name.py" >"$name.py"
done
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
"$py" -sB g451_noise_prefix.py build "$parent" >build.log 2>&1 || { tail -25 build.log >&2; exit 1; }
for name in reference candidate; do
    (cd "$name"; srun --mpi=pmi2 --cpu-bind=cores "$out/native_noise_prefix" music.conf >stdout.txt 2>&1)
done
"$py" -sB g451_noise_prefix.py verify "$seed/l" >comparison.json
sha256sum "$seed"/{inputs.sha256,noise.sha256} "$inputs"/{artifacts.sha256,parents.sha256} \
    "$parent/build/MUSIC" >parents.sha256
cache=(candidate/wnoise_000{8,9}.bin candidate/wnoise_00{10,11,12}.bin)
sha256sum "${cache[@]}" >temporary_noise.sha256
stat -c '%s %n' "${cache[@]}" >temporary_noise.bytes
sha256sum *.py *.cc native_noise_prefix build.log job.sbatch revision.txt music_revision.txt policy.txt \
    parents.sha256 {reference,candidate}/{music.conf,music.conf_log.txt,stdout.txt} \
    comparison.json temporary_noise.{sha256,bytes} >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256 parents.sha256 temporary_noise.sha256
for file in "${cache[@]}"; do test -f "$file" && test ! -L "$file"; done
rm -- "${cache[@]}"
printf '%s\n' "${cache[@]}" >cleaned.txt
sha256sum cleaned.txt >>artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_NOISE_PREFIX_VERIFIED >COMPLETE
