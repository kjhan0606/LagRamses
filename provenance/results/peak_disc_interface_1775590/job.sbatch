#!/bin/bash
#SBATCH --job-name=rar-disc-face
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_interface_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_interface_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_disc_interface.sbatch")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
src=$base/analysis/peak_disc_edge_1775586
(cd "$src";grep -qx DISC_EDGE_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/analysis/peak_disc_interface_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_disc_interface.py" > analysis.py
cp "$src"/{wide19.txt,wide20.txt,wide21.txt,plane20.txt,plane21.txt,curves.tsv,contrast.tsv} .
sha256sum *.txt *.tsv analysis.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB analysis.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 analysis.py decomposition.tsv > artifacts.sha256
echo INTERFACE_VERIFIED > COMPLETE
