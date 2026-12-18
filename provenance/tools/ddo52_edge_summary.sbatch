#!/bin/bash
#SBATCH --job-name=rar-dd52-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_edge_summary_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_edge_summary_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_edge_summary.sbatch")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
src=$base/analysis/ddo52_edge_${2:?}
(cd "$src";grep -qx DDO52_EDGE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/ddo52_edge_summary_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$src" > source.txt
git -C "$repo" show "$rev:provenance/tools/ddo52_edge_summary.py" > verify.py
cp "$src"/{gaps,profiles}{256,512}.csv .
sha256sum *.csv verify.py > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB verify.py
sha256sum job.sbatch revision.txt source.txt inputs.sha256 verify.py summary.csv changes.csv > artifacts.sha256
echo VERIFIED > COMPLETE
