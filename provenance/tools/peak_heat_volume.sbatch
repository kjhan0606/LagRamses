#!/bin/bash
#SBATCH --job-name=rar-l14-precision
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_heat_volume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_heat_volume_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_heat_volume.sbatch")
out=$base/analysis/peak_heat_volume_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_heat_volume.py" > measure.py
git -C "$repo" show "$rev:provenance/results/peak_epoch_pair_1776263/summary.json" > times.json
sha256sum measure.py times.json revision.txt job.sbatch > inputs.sha256
mode=$2
case $mode in
    base) models="l q n";;
    l|q|n) models=$mode;;
    *) exit 2;;
esac
link_run(){
    local model=$1 run=$2 alias=$3 log=rank_0.log
    if [[ $model == l ]];then log=run.log;fi
    ln -s "$run" "$alias"
    sha256sum "$alias"/{registration.json,summary.json,effective.nml,"$log"} >> inputs.sha256
}
for m in $models;do
    run=$base/runs/peak_pilot_l14_1775743_$m
    if [[ $m == l ]];then run=${run}_match_1776256;fi
    (cd "$run";sha256sum --strict --status -c artifacts.sha256)
    link_run "$m" "$run" "$m"
    if [[ $mode == base ]];then
        cmp l/registration.json "$m/registration.json"
    else
        [[ $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
        check=$base/analysis/peak_cooling_recheck_$4
        (cd "$check";grep -Fxq "L14_THERMAL_RECHECK $m $3" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
        link_run "$m" "$base/runs/peak_cooling_${m}_$3" tight
        cmp tight/registration.json "$m/registration.json"
    fi
done
/home/kjhan/miniconda3/bin/python -IsB measure.py "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 times.json measure.py summary.json > artifacts.sha256
echo "L14_HEAT_VOLUME $mode" > COMPLETE
