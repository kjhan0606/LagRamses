#!/bin/bash
#SBATCH --job-name=rar-dd52-pad
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_padding_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_padding_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_padding.sbatch")
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
out=$base/analysis/ddo52_padding_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ddo52_padding.py" > padding.py
for f in native_gap_1775329/native_pairs.csv edge_1775604/gaps{256,512}.csv;do
 path="$rev:provenance/results/ddo52_${f%/*}"
 git -C "$repo" show "$path/${f##*/}" > "${f##*/}"
 git -C "$repo" show "$path/artifacts.sha256" | awk -v file="${f##*/}" '$2==file' | sha256sum -c -
done
sha256sum padding.py *.csv > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB padding.py
sha256sum job.sbatch revision.txt padding.py inputs.sha256 padding.csv > artifacts.sha256
echo VERIFIED > COMPLETE
