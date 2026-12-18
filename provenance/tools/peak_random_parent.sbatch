#!/bin/bash
#SBATCH --job-name=rar-random-parent
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=56G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_random_parent_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_random_parent_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_random_parent.sbatch")
q=$base/initial_conditions/qumond_peak_l13_ic_1768731
grep -Fxq QUMOND_PEAK_L13_IC_MEASURED "$q/COMPLETE"
out=$base/analysis/peak_random_parent_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
for name in lcdm_g434_music_replay qumond_parent_spectra peak_external_field peak_random_parent; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
l=$base/initial_conditions/lcdm_peak_l13_ic_1772684
grep -Fxq LCDM_PEAK_L13_PHASE_AND_MASK_VERIFIED "$l/COMPLETE"
(cd "$q"; grep -E '  (normalization.json|transfer_z99.dat)$' inputs.sha256 | sha256sum --strict --status -c -)
(cd "$l"; grep '  transfer_z99.dat$' artifacts.sha256 | sha256sum --strict --status -c -)
sha256sum revision.txt job.sbatch *.py "$q"/{normalization.json,transfer_z99.dat} "$l/transfer_z99.dat" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python3 -B peak_random_parent.py "$q" "$l" > summary.json 2> measures.txt
sha256sum --strict --status -c inputs.sha256
sha256sum summary.json measures.txt inputs.sha256 > artifacts.sha256
echo RANDOM_PARENT_MEASURED > COMPLETE
