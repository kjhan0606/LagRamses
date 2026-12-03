#!/bin/bash
#SBATCH --job-name=rar-ddo52-hi-beam
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_hi_beam_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_hi_beam_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_hi_beam_${SLURM_JOB_ID:?}
revision=${1:?Pass the full analysis revision}
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo52_hi_common_beam.sbatch")
mkdir "$out"
trap 'touch "$out/FAILED"' ERR
cd "$out"
mkdir revision
git -C "$repo" archive "$revision" provenance/tools \
    provenance/results/rar_feature_sample_20261203/ddo52_maps.json \
    provenance/results/rar_feature_sample_20261203/ddo52_rings.csv | tar -x -C revision
cp "$0" job.sbatch
printf '%s\n' "$revision" > source_revision.txt
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$out/matplotlib"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python revision/provenance/tools/ddo52_hi_common_beam.py \
    "$project/data/littlethings/ddo52" summary.json
sha256sum source_revision.txt job.sbatch summary.json > artifacts.sha256
sha256sum -c artifacts.sha256 --status
printf 'DDO52_COMMON_BEAM_COMPLETE\n' > COMPLETE
