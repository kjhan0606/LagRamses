#!/bin/bash
#SBATCH --job-name=rar-g451-ic-float
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_ic_precision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_ic_precision_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_ic_precision.sbatch)
parent=$base/analysis/zoom_ic_precision_1802438
(cd "$parent"; cmp artifacts.sha256 <(show results/zoom_ic_precision_1802438/artifacts.sha256)
 grep -Fxq TWO_PRECISION_ZOOM_FIELDS_MEASURED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
seed=$base/initial_conditions/g451_seed_pair_1801685
(cd "$seed"; grep -Fxq G451_SHARED_NOISE_Z99_PAIR_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 fields.sha256)
out=$base/analysis/g451_ic_precision_$SLURM_JOB_ID
free=$(df -B1 --output=avail "$base"|tail -1)
((free>48*1024**3))
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
echo "Single-precision replay of the full z=99 G451 L8-L12 pair; reference is job 1801685. IC budget 24 GiB, free $free bytes. No RAMSES evolution, snapshots or backups." >policy.txt
for s in zoom_ic_precision lcdm_g434_music_replay; do show tools/$s.py >"$s.py"; done
ln -s "$seed" double
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE
for model in l q; do
    dir=$out/single/$model
    mkdir -p "$dir"
    cp "$seed/$model/music.conf" "$dir/"
    if [[ $model == q ]]; then
        (cd single/l; sha256sum wnoise_{0008,0009,0010,0011,0012}.bin) >noise.sha256
        for level in 0008 0009 0010 0011 0012;do ln -s "$out/single/l/wnoise_$level.bin" "$dir/wnoise_$level.bin";done
        (cd "$dir"; sha256sum --strict --status -c "$out/noise.sha256")
    fi
    (cd "$dir"; srun --mpi=pmi2 --cpu-bind=cores "$parent/build/MUSIC" music.conf >music.log 2>&1)
    grep -Fiq 'compiled for single precision' "$dir/music.conf_log.txt"
done
(cd single/q; sha256sum --strict --status -c "$out/noise.sha256")
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB zoom_ic_precision.py --full
sha256sum single/{l,q}/ics/level_*/ic_* >fields.sha256
sha256sum "$seed"/{artifacts,fields}.sha256 "$parent"/{artifacts,inputs}.sha256 "$parent/build/MUSIC" single/{l,q}/music.conf *.py >inputs.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 noise.sha256 fields.sha256 comparison.json >artifacts.sha256
echo G451_PRECISION_COMPARISON_MEASURED >COMPLETE
