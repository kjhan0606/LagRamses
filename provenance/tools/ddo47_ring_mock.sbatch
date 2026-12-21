#!/bin/bash
#SBATCH --job-name=rar-d47-ringmock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_ringmock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_ringmock_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
data=/home/kjhan/BackUP/rar/data/littlethings/ddo47
rev=${1:?full source revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo47_ring_mock.sbatch")
root=/gpfs/kjhan/RAR_QUMOND/analysis/ddo47_ringmock_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
git -C "$repo" show "$rev:provenance/tools/ddo47_ring_mock.py" > analyze.py
git -C "$repo" show "$rev:provenance/results/ddo47_inputs/maps.sha256" > maps.sha256
(cd "$data" && sha256sum -c "$root/maps.sha256")
git -C "$repo" show "$rev:provenance/results/ddo47_centroid_1804570/cubes.sha256" > cubes.sha256
sha256sum -c cubes.sha256
git -C "$repo" show "$rev:provenance/tools/ddo168_beam.py" > ddo168_beam.py
git -C "$repo" show "$rev:provenance/results/ddo47_trgb_distance_1804504/8.04/rings.csv" > rings.csv
echo "$rev" > revision.txt
/home/kjhan/miniconda3/bin/python -sB analyze.py "$data" rings.csv
sha256sum summary.csv NA.npz R.npz rings.csv ddo168_beam.py cubes.sha256 maps.sha256 revision.txt analyze.py > artifacts.sha256
sha256sum -c --status artifacts.sha256
touch COMPLETE
