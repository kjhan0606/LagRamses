#!/bin/bash
#SBATCH --job-name=rar-seed-blocks
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=9G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_blocks_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_blocks_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_seed_blocks_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_seed_blocks.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
parent=$base/analysis/peak_cross_gas_ic_1779185
(cd "$parent";grep -Fxq CROSS_GAS_IC_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cp "$parent/masks.json" .
for d in q l;do
    ln -s "$(realpath "$parent/$d")" "$d"
    (cd "$d";grep -E '  ic14/ic_(deltab|pvar_0001[34])$' inputs.sha256 | sha256sum --strict --status -c -)
done
git -C "$repo" show "$1:provenance/tools/peak_seed_blocks.py" > peak_seed_blocks.py
sha256sum *.py masks.json {q,l}/ic14/ic_deltab q/ic14/ic_pvar_00014 l/ic14/ic_pvar_00013 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB peak_seed_blocks.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json masks.json > artifacts.sha256
echo SEED_BLOCKS_VERIFIED > COMPLETE
