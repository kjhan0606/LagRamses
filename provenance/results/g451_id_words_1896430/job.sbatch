#!/bin/bash
#SBATCH --job-name=rar-g451-id-words
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_id_words_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_id_words_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
pack=$2
[[ $rev =~ ^[0-9a-f]{40}$ && $pack =~ ^[0-9]+$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_id_words.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_id_words_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for key in g451_id_words.py g451_repack.py g451_hilbert.py;do show "provenance/tools/$key" >"$key";done
show patch/cuRamses/hilbert.f90 >hilbert.f90
for key in fine:1896245 oct:1896326 repaired:$pack zoom:1896246;do
    IFS=: read -r name id <<<"$key"
    d=$base/analysis/g451_repack_$id
    n=16
    if [[ $name == zoom ]];then n=32;fi
    grep -Fxq "G451_REPACK_VERIFIED_l_$n" "$d/COMPLETE"
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 parents.sha256 checkpoint.sha256)
    sha256sum "$d"/{parents,artifacts,checkpoint}.sha256 >>parents.sha256
    ln -s "$d" "$name"
done
cmp repaired/g451_repack.py g451_repack.py
sha256sum job.sbatch revision.txt parents.sha256 *.py hilbert.f90 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_id_words.py | tee audit.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 parents.sha256 revision.txt job.sbatch audit.txt words.json >artifacts.sha256
echo G451_PARTICLE_ID_CHECKED >COMPLETE
