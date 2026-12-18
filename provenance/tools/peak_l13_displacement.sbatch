#!/bin/bash
#SBATCH --job-name=rar-l13-cdm-cic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_l13_displacement_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_l13_displacement_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
ic=${2:?LCDM seed}
[[ $ic =~ ^[0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_l13_displacement.sbatch")
q=$base/initial_conditions/qumond_peak_l13_ic_1768731
l=$base/initial_conditions/lcdm_peak_l13_ic_$ic
grep -Fxq LCDM_PEAK_L13_PHASE_AND_MASK_VERIFIED "$l/COMPLETE"
grep -Fxq QUMOND_PEAK_L13_IC_MEASURED "$q/COMPLETE"
out=$base/analysis/peak_l13_displacement_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
for name in lcdm_g434_displaced lcdm_g434_trace_density peak_l13_displacement; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for seed in "$l" "$q"; do
    (cd "$seed"; grep -E '  (registration.json|zoom/ics/level_008/ic_deltab|zoom/ics/level_013/ic_(deltab|refmap|posc[xyz]))$' artifacts.sha256 | sha256sum -c --strict --status -)
done
sha256sum revision.txt job.sbatch *.py "$q/artifacts.sha256" "$l/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python3 -B peak_l13_displacement.py "$q" "$l" > summary.json
sha256sum -c --status inputs.sha256
sha256sum summary.json inputs.sha256 > artifacts.sha256
echo L13_CDM_DISPLACEMENT_MEASURED > COMPLETE
