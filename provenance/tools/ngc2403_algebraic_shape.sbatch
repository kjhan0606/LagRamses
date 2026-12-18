#!/bin/bash
#SBATCH --job-name=rar-2403-alg
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_algebraic_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_algebraic_shape_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc2403_algebraic_shape.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc2403_algebraic_shape_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for f in algebraic_shape mesh_shape joint_shape external_halo radial_contrast cpu512_radial_holdout; do
 git -C "$repo" show "$rev:provenance/tools/ngc2403_$f.py" > "ngc2403_$f.py"
done
for f in table2_1751183/mesh_0.{5,7}.json external_halo_1324385/{halo,rings}.csv mesh_shape_1751698/resolution.csv;do
 git -C "$repo" show "$rev:provenance/results/ngc2403_$f" > "${f##*/}"
done
sha256sum *.py *.csv *.json > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB ngc2403_algebraic_shape.py > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 curves.csv distances.csv report.txt > artifacts.sha256
echo ALGEBRAIC_SHAPE_VERIFIED > COMPLETE
