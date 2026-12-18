#!/bin/bash
#SBATCH --job-name=rar-gas-motion
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_motion_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_gas_motion_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_gas_motion_${SLURM_JOB_ID:?}
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_gas_motion.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_gas_motion ramses_snapshot_units;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py job.sbatch revision.txt > inputs.sha256
for pair in q:qepoch_minmod_1774530 qfine:qepoch_minmod_fine_1776009 l:lepoch_1774585 lfine:lepoch_1775998 n:nepoch_minmod_1774584;do
    k=${pair%:*}
    ln -s "$base/runs/peak_parent_${pair#*:}" "$k"
    (cd "$k";grep -Eq '^(Q|N|LCDM)100_EPOCH_VERIFIED$' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    sha256sum "$k"/{inputs.sha256,artifacts.sha256,summary.json} >>inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_gas_motion.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo GAS_MOTION_VERIFIED > COMPLETE
