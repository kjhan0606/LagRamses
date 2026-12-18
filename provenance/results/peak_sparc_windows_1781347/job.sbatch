#!/bin/bash
#SBATCH --job-name=rar-sparc-width
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_sparc_windows_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_sparc_windows_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
base=/gpfs/kjhan/RAR_QUMOND
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_sparc_windows.sbatch")
out=$base/analysis/peak_sparc_windows_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for f in ranking.csv sparc.sha256;do
 git -C "$repo" show "$rev:provenance/results/sparc_baryon_feature_screen_20261203/$f" > "$f"
done
cp "$root"/data/sparc/{SPARC_Lelli2016c.mrt,Rotmod_LTG_official.zip} .
sha256sum -c --strict sparc.sha256
for f in peak_sparc_windows ngc2403_radial_contrast;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
sha256sum job.sbatch revision.txt *.py ranking.csv sparc.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_sparc_windows.py > summary.json
sha256sum --strict --status -c inputs.sha256 sparc.sha256
sha256sum job.sbatch revision.txt inputs.sha256 ranking.csv sparc.sha256 windows.csv required.csv summary.json > artifacts.sha256
echo SPARC_WINDOWS_MEASURED > COMPLETE
