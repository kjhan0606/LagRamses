#!/bin/bash
#SBATCH --job-name=rar-g434-age12
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_elapsed12_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_elapsed12_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
p=$base/analysis/g434_post12_1753583
run=$base/runs/lcdm_g434_twelve_from_1752802/zoom
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_elapsed12.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
root=$base/analysis/g434_elapsed12_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$rev" > revision.txt
(cd "$p"
 grep -Fxq G434_ADAPTIVE_HISTORY_COMPLETE COMPLETE
 sha256sum -c --status results.sha256
 sha256sum -c --status raw.sha256)
cmp "$p/job.sbatch" <(git -C "$repo" show "$rev:provenance/tools/g434_post12.sbatch")
cp "$p"/{run.log,adaptive.json,effective.nml,results.sha256,raw.sha256,inputs.sha256} .
sha256sum -c --status raw.sha256
grep -E '  (adaptive.json|effective.nml|raw.sha256)$' results.sha256 | sha256sum -c --status
cmp "$run/run.log" run.log
cmp "$run/effective.nml" effective.nml
for f in elapsed.json header.bin;do
    git -C "$repo" show "$rev:provenance/results/lcdm_g434_stellar_start_1752802/clock/$f" > "$f"
done
head -c 56 "$run/ic8/ic_deltab" | cmp header.bin -
git -C "$repo" show "$rev:provenance/tools/g434_elapsed12.py" > g434_elapsed12.py
/home/kjhan/miniconda3/bin/python -EB g434_elapsed12.py > elapsed12.json
sha256sum job.sbatch revision.txt results.sha256 g434_elapsed12.py header.bin elapsed.json elapsed12.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo G434_ELAPSED12_COMPLETE > COMPLETE
