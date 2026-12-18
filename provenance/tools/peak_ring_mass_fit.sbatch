#!/bin/bash
#SBATCH --job-name=rar-ring-mass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_mass_fit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_mass_fit_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_ring_mass_fit.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_ring_mass_fit_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for f in mesh_shape joint_shape external_halo radial_contrast cpu512_radial_holdout; do
 git -C "$repo" show "$rev:provenance/tools/ngc2403_$f.py" > "ngc2403_$f.py"
done
for f in table2_1751183/mesh_0.{5,7}.json external_halo_1324385/{halo,rings}.csv mesh_shape_1751698/resolution.csv;do
 git -C "$repo" show "$rev:provenance/results/ngc2403_$f" > "${f##*/}"
done
trap 'touch FAILED' ERR
git -C "$repo" show "$rev:provenance/tools/peak_ring_mass_fit.py" > peak_ring_mass_fit.py
for f in peak_ring_reference_1776186/reference.tsv peak_ring_response_1776198/response.tsv peak_zoom_sparc_1775022/sparc.sha256;do
 git -C "$repo" show "$rev:provenance/results/$f" > "${f##*/}"
done
cp /home/kjhan/BackUP/rar/data/sparc/Rotmod_LTG_official.zip .
grep '  Rotmod_LTG_official.zip$' sparc.sha256 | sha256sum --strict --status -c -
git -C "$repo" show "$rev:provenance/tools/peak_ring_precision.py" > peak_ring_precision.py
sha256sum *.py *.csv *.json *.tsv *.zip sparc.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_ring_mass_fit.py
cmp precision.tsv <(git -C "$repo" show "$rev:provenance/results/peak_ring_precision_1776215/precision.tsv")
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 mass.tsv precision.tsv sparc.sha256 > artifacts.sha256
echo RING_MASS_VERIFIED > COMPLETE
