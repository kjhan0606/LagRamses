#!/bin/bash
#SBATCH --job-name=rar-g451-hilbert
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_hilbert_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_hilbert_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_hilbert.sbatch)
out=$base/analysis/g451_hilbert_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
show provenance/tools/g451_hilbert.py >g451_hilbert.py
show patch/cuRamses/hilbert.f90 >hilbert.f90
cmp hilbert.f90 <(git -C "$repo" show 057190887c8c7136747de8c7921b309fee187268:patch/cuRamses/hilbert.f90)
check(){
    local d=$base/runs/$1 n=$2
    (cd "$d"
     grep -Fxq "$3 q" COMPLETE
     test ! -e FAILED
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
     grep -F "  rank_0.log" logs.sha256 |sha256sum --strict --status -c -
     grep -Fq "  output_$n/data_$n.h5" checkpoint.sha256
     grep -Fq "  output_$n/info_$n.txt" checkpoint.sha256)
    sha256sum "$d"/{artifacts.sha256,checkpoint.sha256,logs.sha256,rank_0.log} >>sources.sha256
    echo "$d/output_$n/data_$n.h5" >>snapshots.txt
}
check g451_extend_q_1804769 00003 G451_EXTENDED_VERIFIED
check g451_step621_q_1804835 00004 G451_STEP621_VERIFIED
grep -Fq 'total_grids=6928501 per-domain min/max/mean=149796/1149510/' "$base/runs/g451_step621_q_1804835/rank_0.log"
sha256sum *.py hilbert.f90 snapshots.txt sources.sha256 revision.txt job.sbatch >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_hilbert.py |tee diagnostic.log
sha256sum --status --strict -c inputs.sha256 sources.sha256
sha256sum job.sbatch revision.txt inputs.sha256 sources.sha256 snapshots.txt diagnostic.log summary.json >artifacts.sha256
echo G451_HILBERT_VERIFIED >COMPLETE
