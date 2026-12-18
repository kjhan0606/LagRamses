#!/bin/bash
#SBATCH --job-name=rar-ddo154-algebraic
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_algebraic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_algebraic_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_algebraic_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ddo154_algebraic_comparison.sbatch")
archive=provenance/results/ddo154_force_grid_1753354
for name in ring_fields.json results.sha256 COMPLETE;do git -C "$repo" show "$1:$archive/$name" > "$name";done
grep -Fxq DDO154_REFERENCE_GRID_COMPLETE COMPLETE
grep '  ring_fields.json$' results.sha256 | sha256sum --strict -c -
git -C "$repo" show "$1:provenance/tools/ddo154_algebraic_comparison.py" > analysis.py
cp "$0" job.sbatch
echo "$1" > revision.txt
sha256sum job.sbatch revision.txt analysis.py ring_fields.json results.sha256 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB analysis.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 analysis.py summary.json > artifacts.sha256
echo DDO154_ALGEBRAIC_VERIFIED > COMPLETE
