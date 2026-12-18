#!/bin/bash
#SBATCH --job-name=rar-2403-cut
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_inner_cut_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_inner_cut_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc2403_inner_cut.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc2403_inner_cut_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ngc2403_inner_cut.py" > cuts.py
for f in curves.csv distances.csv;do
    git -C "$repo" show "$rev:provenance/results/ngc2403_algebraic_shape_1778862/$f" > "$f"
done
sha256sum cuts.py curves.csv distances.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB cuts.py > report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 cuts.csv report.txt > artifacts.sha256
echo INNER_CUT_VERIFIED > COMPLETE
