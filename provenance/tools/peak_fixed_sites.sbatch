#!/bin/bash
#SBATCH --job-name=rar-fixed-sites
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_fixed_sites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_fixed_sites_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_fixed_sites.sbatch")
out=$base/analysis/peak_fixed_sites_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_fixed_sites peak_limit_thermal ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
ln -s "$base/runs/peak_parent_lepoch_1780374" lcdm
ln -s "$base/runs/peak_qfixed_target_1780480" qumond
grep -Fxq LCDM100_LIMITED_VERIFIED lcdm/COMPLETE
grep -Fxq Q_FIXED_TARGET_VERIFIED qumond/COMPLETE
cmp lcdm/selection.json qumond/selection.json
for d in lcdm qumond;do
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{inputs.sha256,artifacts.sha256,selection.json} >> sources.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_fixed_sites.py > flow.json
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt *.py sources.sha256 flow.json > artifacts.sha256
echo FIXED_SITES_MEASURED > COMPLETE
