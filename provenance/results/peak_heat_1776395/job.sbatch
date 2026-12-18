#!/bin/bash
#SBATCH --job-name=rar-l14-heat
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_heat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_heat_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_heat.sbatch")
out=$base/analysis/peak_heat_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_heat.py" > measure.py
git -C "$repo" show "$rev:provenance/results/peak_match_clock_1776236/summary.json" > clock.json
sha256sum measure.py clock.json revision.txt job.sbatch > inputs.sha256
test "$2" = 1776256
for m in l q n;do
    run=$base/runs/peak_pilot_l14_1775743_$m
    marker="L14_FIRST_STEP_VERIFIED $m"
    if [[ $m == l ]];then run=${run}_match_$2;marker=L14_MATCHED_STEP_VERIFIED;fi
    (cd "$run";grep -Fxq "$marker" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    ln -s "$run" "$m"
    cmp "$run/registration.json" l/registration.json
    sha256sum "$run"/{artifacts.sha256,effective.nml,registration.json,summary.json} >> inputs.sha256
done
/home/kjhan/miniconda3/bin/python -IsB measure.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 clock.json summary.json > artifacts.sha256
echo L14_HEAT_MEASURED > COMPLETE
