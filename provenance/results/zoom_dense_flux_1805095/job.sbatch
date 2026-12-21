#!/bin/bash
#SBATCH --job-name=rar-dense-closure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_dense_closure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_dense_closure_%j.err
set -Eeuo pipefail
module purge
module load intel/tbb/2022.3
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=77479f5324cedce3e81a02180b0ea92bf49456c1
src=$base/runs/zoom_dense_flux_1805095
out=$base/analysis/zoom_dense_closure_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
(cd "$src"; sha256sum --strict --status -c inputs.sha256; grep -Fxq 74 FAILED; grep -q 'nonpositive raw evolving gas internal energy' run/rank_1.log)
ln -s "$src/run" .
git -C "$repo" show "$rev:provenance/tools/zoom_dense_flux.py" >zoom_dense_flux.py
git -C "$repo" show "$rev:provenance/results/zoom_gas_predictor_1805016/1805007/gravity_kicks_00025_rank00002.tsv" >reference.tsv
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB zoom_dense_flux.py analyse >result.json
sha256sum "$src/inputs.sha256" job.sbatch zoom_dense_flux.py reference.tsv result.json run/{step_exit.txt,faces.tsv,rank_*.log,gravity_kicks_00025_rank00002.tsv,composite_epoch_00051_rank00002_leaf.tsv} >artifacts.sha256
echo EXPECTED_DENSE_FAILURE_REPRODUCED >COMPLETE
