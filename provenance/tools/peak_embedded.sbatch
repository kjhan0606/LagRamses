#!/bin/bash
#SBATCH --job-name=rar-embedded
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_embedded_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_embedded_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_embedded.sbatch")
q=$base/initial_conditions/qumond_peak_l13_ic_1768731
grep -Fxq QUMOND_PEAK_L13_IC_MEASURED "$q/COMPLETE"
out=$base/analysis/peak_embedded_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
for name in lcdm_g434_music_replay qumond_parent_spectra peak_external_field peak_embedded; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
prior=$base/analysis/peak_external_field_1772782
(cd "$prior"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$q"; grep -E '  (normalization.json|transfer_z99.dat)$' inputs.sha256 | sha256sum --strict --status -c -)
sha256sum revision.txt job.sbatch *.py "$q"/{normalization.json,transfer_z99.dat} "$q/zoom/ics/level_008/ic_deltab" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python3 -B peak_embedded.py "$q" > summary.json 2> measures.txt
sha256sum --strict --status -c inputs.sha256
sha256sum summary.json measures.txt inputs.sha256 > artifacts.sha256
echo EMBEDDED_FIELDS_MEASURED > COMPLETE
