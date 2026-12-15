#!/bin/bash
#SBATCH --job-name=rar-shape52
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_shape52_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_shape52_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_shape.sbatch")
src=$base/analysis/rar_marginal_1759449
out=$base/analysis/rar_shape52_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 67108864
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
parent() {
    (cd "$src";grep -Fxq MARGINAL_TESTS_PASSED COMPLETE
     echo "6f828635af40aa67327945465fa4efc039afb10a8b46923b0c52a843c55eb9bf  artifacts.sha256"|sha256sum --status -c
     sha256sum --status -c inputs.sha256 artifacts.sha256)
}
parent
echo "$rev" > revision.txt
cp "$0" job.sbatch
cp "$src"/{report.json,ddo52.csv} .
git -C "$repo" show "$rev:provenance/tools/ddo52_shape.py" > ddo52_shape.py
sha256sum job.sbatch revision.txt ddo52_shape.py ddo52.csv report.json > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs ddo52_shape.py
parent
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 polygon.json ddo52_shape.pdf > artifacts.sha256
echo SHAPE52_VERIFIED > COMPLETE
