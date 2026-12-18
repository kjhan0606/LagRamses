#!/bin/bash
#SBATCH --job-name=rar-peak-external
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_external_field_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_external_field_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_external_field.sbatch")
q=$base/initial_conditions/qumond_peak_l13_ic_1768731
grep -Fxq QUMOND_PEAK_L13_IC_MEASURED "$q/COMPLETE"
out=$base/analysis/peak_external_field_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
for name in lcdm_g434_music_replay peak_external_field; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
field=$q/zoom/ics/level_008/ic_deltab
echo "aefa0d2a34f178f9a339f1dcfcd83c1cd0718dc28970a42d472f241d9525bbdb  $field" | sha256sum --strict --status -c -
sha256sum revision.txt job.sbatch *.py "$field" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python3 -B peak_external_field.py "$field" > summary.json 2> measures.txt
sha256sum -c --status inputs.sha256
sha256sum summary.json measures.txt inputs.sha256 > artifacts.sha256
echo PEAK_EXTERNAL_FIELD_MEASURED > COMPLETE
