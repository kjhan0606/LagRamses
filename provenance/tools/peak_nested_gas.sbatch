#!/bin/bash
#SBATCH --job-name=rar-nested-gas
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_nested_gas_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_nested_gas_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
out=$base/peak_nested_gas_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_nested_gas.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_nested_gas.py" > peak_nested_gas.py
src=$base/peak_initial_gas_match_1777820
(cd "$src";sha256sum --strict --status -c artifacts.sha256)
ln -s "$src/contrast.tsv" .
if [[ $2 == control ]];then
    n=$base/peak_aperture_gravity_1777563
    (cd "$n";grep -Fxq nzoom mode.txt;grep -Fxq APERTURE_GRAVITY_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    ln -s "$n/gravity.tsv" newton.tsv
    git -C "$repo" show "$1:provenance/results/peak_gravity_pair_1776909/paired.tsv" > paired.tsv
    /home/kjhan/miniconda3/bin/python -sB -c 'import json,sys; assert abs(json.load(open(sys.argv[1]))["a"]/.01007596192292711-1)<1e-10' "$n/summary.json"
else
    [[ $2 == pair ]]
fi
sha256sum *.py *.tsv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_nested_gas.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo NESTED_GAS_VERIFIED > COMPLETE
