#!/bin/bash
#SBATCH -J rar-popiii
#SBATCH -p normal
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=1G
#SBATCH -t 00:05:00
#SBATCH -o /gpfs/kjhan/RAR_QUMOND/logs/rar_popiii_%j.out
#SBATCH -e /gpfs/kjhan/RAR_QUMOND/logs/rar_popiii_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=/gpfs/kjhan/LRD_JWST/external/g2_candidates/heger_woosley2010_popiii/table8.dat.gz
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_popiii.sbatch")
d=$base/runs/rar_popiii_$SLURM_JOB_ID
mkdir "$d"
cd "$d"
echo "$1" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$1" provenance/tools/rar_popiii.py simulation/snrt/config/g2_heger_woosley2010_popiii_candidate_contract_v1.json provenance/results/g434_birth_domain_1752049/low/allow/run.log.gz | tar -x
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB provenance/tools/rar_popiii.py "$src" provenance/results/g434_birth_domain_1752049/low/allow/run.log.gz > report.json
sha256sum revision.txt job.sbatch report.json provenance/tools/rar_popiii.py > artifacts.sha256
touch COMPLETE
