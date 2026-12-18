#!/bin/bash
#SBATCH --job-name=rar-l14-recheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cooling_recheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cooling_recheck_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_cooling_recheck.sbatch")
out=$base/analysis/peak_cooling_recheck_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
model=$2
id=$3
[[ $id =~ ^[0-9]+$ ]]
case $model in
 l) anchor=$base/runs/peak_pilot_l14_1775743_l_match_1776256;log=run.log;;
 q|n) anchor=$base/runs/peak_pilot_l14_1775743_$model;log=rank_0.log;;
 *) exit 2;;
esac
src=$base/runs/peak_cooling_${model}_$id
test -s "$src/summary.json"
grep -Fq 'Run completed' "$src/$log"
if grep -Eiq 'failed to converge|FATAL:|ERROR:|MPI_ABORT|NaN/Inf detected' "$src/$log";then exit 1;fi
(cd "$src";sha256sum --strict --status -c inputs.sha256)
(cd "$anchor";sha256sum --strict --status -c artifacts.sha256)
cmp "$anchor/effective.nml" <(sed 's/^  cooling_varmax=256.0d0$/  cooling_varmax=4.0d0/' "$src/effective.nml")
git -C "$repo" show "$rev:provenance/tools/peak_cooling_pair.py" > measure.py
ln -s "$src/$log" "$log"
sha256sum measure.py job.sbatch revision.txt "$src"/{inputs.sha256,summary.json,effective.nml,"$log"} "$anchor/artifacts.sha256" > inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB measure.py "$model" "$anchor" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 measure.py summary.json > artifacts.sha256
echo "L14_THERMAL_RECHECK $model $id" > COMPLETE
