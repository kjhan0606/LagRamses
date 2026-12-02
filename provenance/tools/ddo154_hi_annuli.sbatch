#!/bin/bash
#SBATCH --job-name=rar-ddo154-hi-annuli
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_hi_annuli_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_hi_annuli_%j.err
set -Eeuo pipefail
umask 077

project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
maps=$project/data/littlethings/ddo154
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_hi_annuli_${SLURM_JOB_ID:?}
revision=${1:?Pass the full Git revision}
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"

mkdir "$out"
trap 'touch "$out/FAILED"' ERR
cp -p "$0" "$out/job.sbatch"
git -C "$repo" show "$revision:provenance/tools/ddo154_hi_annuli.py" > "$out/analysis.py"
git -C "$repo" show "$revision:provenance/results/ddo154_littlethings_inputs_20261202/inputs.sha256" > "$out/maps.sha256"
(cd "$maps" && sha256sum -c "$out/maps.sha256" --status)
printf '%s\n' "$revision" > "$out/source_revision.txt"

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 "$out/analysis.py" "$maps" "$out/profiles"
(cd "$out" && sha256sum job.sbatch analysis.py maps.sha256 source_revision.txt \
    profiles/annuli.csv profiles/summary.json > artifacts.sha256 && sha256sum -c artifacts.sha256 --status)
printf 'DDO154_HI_MAP_SENSITIVITY_COMPLETE\n' > "$out/COMPLETE"
