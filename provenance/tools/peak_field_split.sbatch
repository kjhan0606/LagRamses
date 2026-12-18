#!/bin/bash
#SBATCH --job-name=rar-split
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_field_split_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_field_split_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_field_split.sbatch")
q=$base/initial_conditions/qumond_peak_l13_ic_1768731
grep -Fxq QUMOND_PEAK_L13_IC_MEASURED "$q/COMPLETE"
out=$base/analysis/peak_field_split_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
for name in lcdm_g434_music_replay qumond_parent_spectra peak_external_field peak_embedded peak_field_split; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
prior=$base/analysis/peak_embedded_1772825
grep -Fxq EMBEDDED_FIELDS_MEASURED "$prior/COMPLETE"
(cd "$prior"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$q"; grep -E '  (normalization.json|transfer_z99.dat)$' inputs.sha256 | sha256sum --strict --status -c -)
sha256sum revision.txt job.sbatch *.py "$q"/{normalization.json,transfer_z99.dat} "$prior/summary.json" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python3 -B peak_field_split.py "$q" "$prior/summary.json" > summary.json 2> measures.txt
sha256sum --strict --status -c inputs.sha256
sha256sum summary.json measures.txt inputs.sha256 > artifacts.sha256
echo FIELD_SPLIT_MEASURED > COMPLETE
