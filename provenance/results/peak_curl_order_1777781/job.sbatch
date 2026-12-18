#!/bin/bash
#SBATCH --job-name=rar-curl-order
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_curl_order_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_curl_order_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_curl_order.sbatch")
case "$mode" in
    test) run=none ;;
    l) run=$base/runs/peak_zoom_lepoch_1776871; flag=LCDM_ZOOM_EARLY_VERIFIED ;;
    q) run=$base/runs/peak_dual_series_1776625; flag=DUAL_SERIES_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_curl_order_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$mode" > mode.txt
echo "$run" > source.txt
echo "Check centred L14 force curl on existing data or synthetic arrays. Tables only, no snapshots or backups." > output_policy.txt
if [[ $mode != test ]];then
(cd "$run";grep -Fxq "$flag" COMPLETE;sha256sum --strict --status -c artifacts.sha256)
if [[ $mode == q ]];then
    (cd "$run";sha256sum --strict --status -c full.sha256)
fi
ln -s "$run" run
fi
git -C "$repo" archive "$rev" provenance/tools/{peak_zoom_curl,lcdm_g205_spatial_refinement_z49}.py | tar -xf -
sha256sum provenance/tools/*.py > inputs.sha256
if [[ $mode != test ]];then sha256sum "$run/artifacts.sha256" >> inputs.sha256;fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_zoom_curl.py "$mode" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch *.txt inputs.sha256 summary.json > artifacts.sha256
echo CURL_ORDER_MEASURED > COMPLETE
