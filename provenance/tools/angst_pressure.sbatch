#!/bin/bash
#SBATCH --job-name=rar-angst-pressure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_pressure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_pressure_%j.err
set -euo pipefail
umask 077
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
source=provenance/tools/angst_pressure.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$source")
out=/gpfs/kjhan/RAR_QUMOND/analysis/angst_pressure_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
base=provenance/results
meta=$base/vla_angst_metadata
light=$base/vla_angst_light_1763831
hi=$base/angst_hi0_1763900
fields=$base/angst_field_1763987
git -C "$repo" archive "$rev" provenance/tools/{angst_pressure,vla_angst_metadata}.py \
    "$meta"/{screen,s4g_geometry}.csv "$light"/{beams.csv,artifacts.sha256} \
    "$hi"/{maps.csv,artifacts.sha256} "$fields"/{fields.csv,artifacts.sha256} | tar -xf -
for parent in "$light" "$hi" "$fields"; do
    (cd "$parent"; sha256sum -c --ignore-missing artifacts.sha256)
done
sha256sum provenance/tools/*.py "$meta"/*.csv "$light"/beams.csv "$hi"/maps.csv "$fields"/fields.csv > parents.sha256
export OPENBLAS_NUM_THREADS=1
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -EsB provenance/tools/angst_pressure.py \
    "$root/data/vla_angst/hi_moment0_20261216" "$meta" "$light/beams.csv" "$hi/maps.csv" "$fields/fields.csv"
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 pressure.csv > artifacts.sha256
echo ANGST_PRESSURE_COMPLETE > COMPLETE
