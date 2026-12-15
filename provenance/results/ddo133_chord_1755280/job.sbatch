#!/bin/bash
#SBATCH --job-name=rar-d13-chord
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_chord_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_chord_%j.err
set -euo pipefail
umask 077
module purge
module load intel/tbb/2022.3
repo=$PWD
cmp "$0" <(git show "$1:provenance/tools/ddo133_chord.sbatch")
d=/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_chord_$SLURM_JOB_ID
mkdir "$d"
cd "$d"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" archive "$1" provenance/tools/ddo133_chord.py provenance/results/ddo133_{shellbeam_1754629,quadrupole_1754656,static_1754744}/{artifacts.sha256,products} | tar -xf -
for dir in provenance/results/ddo133_*; do
    (cd "$dir"; grep '  products/' artifacts.sha256 | sha256sum -c --status)
done
sha256sum provenance/results/ddo133_*/artifacts.sha256 > parents.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB provenance/tools/ddo133_chord.py
sha256sum revision.txt job.sbatch parents.sha256 cases.csv summary.csv > artifacts.sha256
echo DDO133_CHORD_COMPLETE > COMPLETE
