#!/bin/bash
#SBATCH --job-name=rar-flux-axes
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_flux_axes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_flux_axes_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_flux_axes.sbatch")
case "$2" in
gate) src=$base/runs/peak_parent_flux_gate_b1774224; marker=FLUX_TWO_STEPS_VERIFIED;;
replay) src=$base/analysis/peak_parent_flux_report_1774253; marker=FLUX_EVENT_VERIFIED;;
*) exit 2;;
esac
(cd "$src";grep -Fxq "$marker" COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/analysis/peak_parent_flux_axes_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src"/{jobid.txt,flux.json} .
grep '^RAR_QUMOND_FLUX' "$src/rank_12.log" > rank_12.log
for name in peak_parent_flux peak_parent_flux_axes;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
sha256sum job.sbatch revision.txt jobid.txt rank_12.log flux.json *.py "$src/artifacts.sha256" > inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_parent_flux_axes.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt jobid.txt inputs.sha256 rank_12.log flux.json axes.tsv > artifacts.sha256
echo AXIS_BUDGET_VERIFIED > COMPLETE
