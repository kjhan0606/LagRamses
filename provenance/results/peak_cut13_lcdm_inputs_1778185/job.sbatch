#!/bin/bash
#SBATCH --job-name=rar-cut13-lic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_lcdm_inputs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_lcdm_inputs_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cut13_lcdm_inputs.sbatch")
out=$base/analysis/peak_cut13_lcdm_inputs_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
ln -s "$base/runs/peak_pilot_l14_1775743_l" prior
(cd prior;grep -Fxq "L14_FIRST_STEP_VERIFIED l" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for i in {8..13};do
    ln -s "prior/ic$i" .
    cmp -i 52 "ic$i/ic_pvar_00013" "$base/runs/peak_dual_l14_1776485/ic$i/ic_pvar_00014"
done
for p in peak_cut13_lcdm_inputs lcdm_peak_l13_gate lcdm_g434_trace_density lcdm_g434_metal_layout lcdm_g434_metal_pair;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
sha256sum prior/{inputs,artifacts}.sha256 *.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_cut13_lcdm_inputs.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch matched.json summary.json > artifacts.sha256
echo CUT13_LCDM_INPUTS_VERIFIED > COMPLETE
