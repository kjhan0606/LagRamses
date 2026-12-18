#!/bin/bash
#SBATCH --job-name=rar-work-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_work_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_work_compare_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_work_compare.sbatch")
root=$base/analysis/peak_work_compare_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_work_compare peak_oct_energy ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
ln -s "$base/runs/peak_parent_lepoch_1775998" llegacy
ln -s "$base/runs/peak_parent_lepoch_1780046" lwork
grep -Fxq LCDM100_EPOCH_VERIFIED llegacy/COMPLETE
grep -Fxq LCDM100_WORK_VERIFIED lwork/COMPLETE
for d in llegacy lwork;do
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{inputs.sha256,artifacts.sha256} >> sources.sha256
done
cmp llegacy/effective.nml lwork/effective.nml
cmp <(grep -E '  (ic8|ssp)/' llegacy/inputs.sha256) <(grep -E '  (ic8|ssp)/' lwork/inputs.sha256)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_work_compare.py > comparison.json
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt *.py sources.sha256 comparison.json > artifacts.sha256
echo WORK_COMPARISON_VERIFIED > COMPLETE
