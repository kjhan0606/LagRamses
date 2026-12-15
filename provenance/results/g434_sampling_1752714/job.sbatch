#!/bin/bash
#SBATCH --job-name=rar-g434-scale
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_sampling_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_sampling_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/runs/g434_sampling_$SLURM_JOB_ID
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_sampling.sbatch")
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" archive "$1" provenance/tools/lcdm_g434_{sampling,holdback}.py \
    provenance/results/{lcdm_g434_stellar_start_1752536/zoom/effective.nml,g434_cool13_1752272/adaptive/header.json,ddo154_force_grid_1749741/profile.json} |tar -x
cmp provenance/results/lcdm_g434_stellar_start_1752536/zoom/effective.nml "$base/runs/lcdm_g434_stellar_start_1752536/zoom/effective.nml"
cmp provenance/results/g434_cool13_1752272/adaptive/header.json "$base/runs/g434_cool13_1752272/adaptive/header.json"
sha256sum job.sbatch revision.txt provenance/tools/*.py provenance/results/*/*/* provenance/results/ddo154_force_grid_1749741/profile.json > inputs.sha256
python3 -EB provenance/tools/lcdm_g434_sampling.py > sampling.json
sha256sum inputs.sha256 bounds.tsv sampling.json > results.sha256
sha256sum -c --status results.sha256
echo G434_SAMPLING_COMPLETE > COMPLETE
