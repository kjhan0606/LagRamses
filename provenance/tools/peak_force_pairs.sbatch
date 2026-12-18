#!/bin/bash
#SBATCH --job-name=rar-force-pairs
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_pairs_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_force_pairs_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_force_pairs.sbatch")
root=$base/analysis/peak_force_pairs_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_force_pairs.py" > peak_force_pairs.py
for run in peak_dual_series_1776625 peak_dual_newton_1777551 peak_dual_l14_1776485 peak_cross_gas_step_1779192 peak_cross_gas_newton_1779229;do
    (cd "$base/runs/$run";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum "$base/runs/$run"/{inputs.sha256,artifacts.sha256,COMPLETE} >> parents.txt
done
/home/kjhan/miniconda3/bin/python -B peak_force_pairs.py > comparison.json
sha256sum --status -c parents.txt
sha256sum revision.txt peak_force_pairs.py parents.txt comparison.json > artifacts.sha256
echo FORCE_PAIRS_VERIFIED > COMPLETE
