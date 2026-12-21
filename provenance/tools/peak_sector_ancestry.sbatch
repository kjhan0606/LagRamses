#!/bin/bash
#SBATCH --job-name=rar-mz-ancestry
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mz_ancestry_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mz_ancestry_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
parent=$base/runs/peak_origin9_q_KVGGRMLJ
out=$base/analysis/mz_ancestry_${SLURM_JOB_ID:?}
rev=${1:?Supply source revision}
src=provenance/tools
ref=provenance/results/peak_origin9_q_1798055
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$src/peak_sector_ancestry.sbatch")
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" "$src/peak_sector_ancestry.py" "$ref"/{summary,origin}.json | tar -xf -
test ! -e "$parent/FAILED"
grep -Fxq 'Z9_SECTOR_ORIGIN_VERIFIED q -z' "$parent/COMPLETE"
grep -Fxq 1801040 "$parent/jobid.txt"
grep -Fxq bc27d92b4206227529a11fe80b56f951be7a32a8 "$parent/revision.txt"
awk '$2=="summary.json" || $2=="origin.json"' "$parent/artifacts.sha256" > parent.sha256
test "$(wc -l <parent.sha256)" = 2
mkdir sector
cp "$parent"/{summary,origin}.json sector/
(cd sector;sha256sum -c --status ../parent.sha256)
sha256sum "$src/peak_sector_ancestry.py" "$ref"/*.json sector/*.json parent.sha256 > inputs.sha256
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun /home/kjhan/miniconda3/bin/python -EsB "$src/peak_sector_ancestry.py" "$ref" sector
sha256sum -c --status inputs.sha256
sha256sum ancestry.csv revision.txt job.sbatch inputs.sha256 > artifacts.sha256
echo COMPLETE > COMPLETE
