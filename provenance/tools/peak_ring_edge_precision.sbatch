#!/bin/bash
#SBATCH --job-name=rar-edge-prec
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_edge_precision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_edge_precision_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ring_edge_precision.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_ring_edge_precision_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for f in mesh_shape joint_shape external_halo radial_contrast cpu512_radial_holdout; do
 git -C "$repo" show "$rev:provenance/tools/ngc2403_$f.py" > "ngc2403_$f.py"
done
ln -s /gpfs/kjhan/RAR_QUMOND/analysis/peak_ring_edge_${2:-1776649} planes
(cd planes;grep -Fxq RING_EDGE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 planes.sha256)
if [[ $# == 2 ]];then
    grep -Fxq 22 planes/levels.txt
    cp planes/levels.txt .
else
    echo "19 20 21" > levels.txt
fi
for p in peak_disc_edge peak_ring_edge_precision;do
    git -C "$repo" show "$rev:provenance/tools/$p.py" > "$p.py"
done
for f in peak_ring_reference_1776186/reference.tsv peak_ring_precision_1776215/precision.tsv peak_zoom_sparc_1775022/sparc.sha256;do
 git -C "$repo" show "$rev:provenance/results/$f" > "${f##*/}"
done
cp /home/kjhan/BackUP/rar/data/sparc/Rotmod_LTG_official.zip .
grep '  Rotmod_LTG_official.zip$' sparc.sha256 | sha256sum --strict --status -c -
sha256sum *.py planes/planes.sha256 *.tsv *.zip sparc.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_ring_edge_precision.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 levels.txt distances.tsv summary.json sparc.sha256 > artifacts.sha256
echo EDGE_PRECISION_VERIFIED > COMPLETE
