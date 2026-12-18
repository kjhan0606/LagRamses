#!/bin/bash
#SBATCH --job-name=rar-ref-force
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_force_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_reference_force.sbatch")
out=$base/analysis/peak_reference_force_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/initial_conditions/peak_parent_music_1772889" pilot
ln -s "$base/initial_conditions/peak_reference_ic_1781020" reference
grep -Fxq PAIRED_REFERENCE_FIELDS_VERIFIED reference/COMPLETE
for d in pilot reference;do
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
done
for name in peak_reference_force peak_reference_ic peak_uniform_force;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py {pilot,reference}/{normalization.json,artifacts.sha256,q/ics/level_008/ic_deltab} > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u PYTHONPATH -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB peak_reference_force.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo REFERENCE_FORCE_VERIFIED > COMPLETE
