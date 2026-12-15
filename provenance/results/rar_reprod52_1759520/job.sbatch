#!/bin/bash
#SBATCH --job-name=rar-reprod52
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:04:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_reprod52_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_reprod52_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
f=/home/kjhan/BackUP/rar/artifacts/RAR_Paper_I_MNRAS_63c61ff_evidence.zip
echo "fe94ceaa7f3d7555ef449f7f768c7d5e698f3a1b45fb28b5f0e5cd46c5015962  $f" |sha256sum --status -c
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
out=$base/analysis/rar_reprod52_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"; trap 'touch FAILED' ERR
cp "$0" job.sbatch
py=/home/kjhan/miniconda3/bin/python
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$out/mpl"
sha256sum "$f" > source.sha256
"$py" -Bs -m zipfile -e "$f" archive
(cd archive;sha256sum --status -c artifacts.sha256 inputs.sha256;cd shape;sha256sum --status -c artifacts.sha256 inputs.sha256)
(cd archive/provenance/tools; "$py" -Bs -m unittest -v test_rar_marginal) > tests.log 2>&1
"$py" -Bs archive/provenance/tools/rar_marginal.py
"$py" -Bs archive/shape/ddo52_shape.py
for file in report.json pairs.csv ddo52.csv;do cmp "$file" "archive/$file";done
for file in polygon.json ddo52_shape.pdf;do cmp "$file" "archive/shape/$file";done
sha256sum job.sbatch source.sha256 tests.log report.json pairs.csv ddo52.csv polygon.json ddo52_shape.pdf > artifacts.sha256
sha256sum --status -c artifacts.sha256 source.sha256
echo VERIFIED_PAPER_I_63c61ff > COMPLETE
