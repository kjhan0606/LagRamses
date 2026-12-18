#!/bin/bash
#SBATCH --job-name=rar-d52-common
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_common_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_common_shape_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_common_shape.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_common_shape_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for f in common_shape ring_covariance; do
 git -C "$repo" show "$rev:provenance/tools/ddo52_$f.py" > "ddo52_$f.py"
done
for f in native_1775315/native{128,256,512}.json native_gap_1775329/native_pairs.csv pressure_contrast_covariance_1767219/covariance.json natural_score_1765015/{manifest,plan,full_ring}.json; do
 src="$rev:provenance/results/ddo52_${f%/*}"
 git -C "$repo" show "$src/${f##*/}" > "${f##*/}"
 git -C "$repo" show "$src/artifacts.sha256" | awk -v name="${f##*/}" '$2==name' | sha256sum -c -
done
sha256sum *.py *.csv *.json > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB ddo52_common_shape.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 counts.csv summary.json > artifacts.sha256
echo MOCK_COUNTS_VERIFIED > COMPLETE
