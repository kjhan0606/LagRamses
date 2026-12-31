#!/bin/bash
#SBATCH --job-name=rar-g451-l13-geometry
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_geometry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_geometry_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_l13_geometry.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
reference=zoom_target_grids_1801667
geometry=$base/analysis/$reference
music_revision=$base/initial_conditions/qumond_g434_zoom_ic_1762920/music_revision.txt
seed=$base/initial_conditions/g451_seed_pair_1801685
lcdm=lcdm_peak_l13_ic_1772684
qumond=qumond_peak_l13_ic_1768731
left=$base/initial_conditions/$lcdm
right=$base/initial_conditions/$qumond
out=$base/analysis/g451_l13_geometry_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir l q
for model in l q; do
    show "results/$reference/g451_$model.conf" >"$model/base.conf"
    cmp "$model/base.conf" "$seed/$model/music.conf"
done
show "results/$reference/summary.json" >reference.json
show results/lcdm_photometric_zoom_1578501/points_g451.txt >points.txt
cmp points.txt "$seed/points.txt"
grep -Fxq SIX_PAIRED_NATIVE_GRIDS_VERIFIED "$geometry/COMPLETE"
grep -Fxq G451_SHARED_NOISE_Z99_PAIR_VERIFIED "$seed/COMPLETE"
for name in "$reference" "$lcdm" "$qumond"; do
    root=$base/initial_conditions/$name
    if [[ "$name" == "$reference" ]]; then
        root=$geometry
        pattern='  native_geometry$'
        manifest=inputs.sha256
    elif [[ "$name" == "$lcdm" ]]; then
        pattern='  transfer_z99\.dat$'
        manifest=artifacts.sha256
    else
        pattern='  (transfer_z99\.dat|normalization\.json)$'
        manifest=inputs.sha256
    fi
    (cd "$root"; show "results/$name/$manifest" | grep -E "$pattern" | sha256sum --strict --status -c -)
done
show "results/$qumond/inputs.sha256" |
    awk -v file="$music_revision" '$2=="music_revision.txt"{print $1 "  " file}' |
    sha256sum --strict --status -c -
sha256sum "$geometry/native_geometry" "$music_revision" "$left/transfer_z99.dat" \
    "$right"/{transfer_z99.dat,normalization.json} "$seed/inputs.sha256" >parents.sha256
# Verify the previous transfer tables against the original G451 seed inputs.
(cd "$seed"; grep -E '/transfer_z99\.dat$' inputs.sha256 | sha256sum --strict --status -c -)
for f in g451_l13_geometry zoom_target_grids dwarf_zoom_regions dwarf_enclosure rar_dwarf_rank; do
    show "tools/$f.py" >"$f.py"
done
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 1024**3 ))
printf '%s\n' "Geometry check only. Zero IC fields, noise files, snapshots and backups. Free bytes $free. Inputs $out/{l,q}/music.conf." >policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE
py=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$py" -sB g451_l13_geometry.py prepare \
    "$left/transfer_z99.dat" "$right/transfer_z99.dat" "$right/normalization.json" >inputs.json
for model in l q; do
    (cd "$model"; srun --mpi=pmi2 --cpu-bind=cores "$geometry/native_geometry" music.conf >stdout.txt 2>&1)
done
env -u LD_LIBRARY_PATH "$py" -sB g451_l13_geometry.py verify >geometry.json
sha256sum *.py reference.json points.txt job.sbatch revision.txt policy.txt parents.sha256 \
    inputs.json geometry.json {l,q}/{base.conf,music.conf,music.conf_log.txt,stdout.txt} >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256 parents.sha256
echo G451_L13_GEOMETRY_VERIFIED >COMPLETE
