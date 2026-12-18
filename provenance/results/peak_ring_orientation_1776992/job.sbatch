#!/bin/bash
#SBATCH --job-name=rar-ring-axis
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_orientation_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_orientation_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ring_orientation.sbatch")
out=$base/peak_ring_orientation_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for p in peak_disc_edge peak_ring_orientation;do
    git -C "$repo" show "$rev:provenance/tools/$p.py" > "$p.py"
done
case "$2" in
    base) jobs="1776649 1776944" ;;
    full) jobs="1776649 1776944 1776892" ;;
    *) exit 2 ;;
esac
for j in $jobs;do
    ln -s "$base/peak_ring_edge_$j" "bank_$j"
    (cd "bank_$j";grep -Fxq RING_EDGE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 planes.sha256)
    cmp peak_disc_edge.py <(sed "s/^def radial(cols,count):$/def radial(cols,count,r=r):/" "bank_$j/peak_disc_edge.py")
done
sha256sum *.py bank_*/{planes.sha256,summary.json,levels.txt} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_ring_orientation.py > restart.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 restart.txt contrasts.npz orientation.tsv > artifacts.sha256
echo RING_ORIENTATION_VERIFIED > COMPLETE
