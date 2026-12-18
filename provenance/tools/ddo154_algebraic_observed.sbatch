#!/bin/bash
#SBATCH --job-name=rar-ddo154-observed
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_observed_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_observed_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_observed_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ddo154_algebraic_observed.sbatch")
git -C "$repo" show "$1:provenance/tools/ddo154_algebraic_observed.py" > analysis.py
git -C "$repo" show "$1:provenance/results/ddo154_algebraic_1778186/summary.json" > algebraic.json
cp /home/kjhan/BackUP/rar/data/littlethings/iorio2017/ddo154_onlinetab.txt iorio.txt
cp "$0" job.sbatch
echo "$1" > revision.txt
sha256sum job.sbatch revision.txt analysis.py algebraic.json iorio.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB analysis.py
sha256sum --strict -c inputs.sha256
sha256sum job.sbatch revision.txt analysis.py algebraic.json iorio.txt inputs.sha256 rings.csv summary.json > artifacts.sha256
echo DDO154_OBSERVED_COMPLETE > COMPLETE
