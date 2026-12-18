#!/bin/bash
#SBATCH --job-name=rar-cfl
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_cfl_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_cfl_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_cfl.sbatch")
src=$base/runs/peak_parent_hllc_replay_b1773640
(cd "$src";grep -Fxq 1773663 jobid.txt;grep -Fxq HLLC_LOGS_CAPTURED CAPTURED;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
out=$base/analysis/peak_parent_cfl_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src"/{effective.nml,rank_*.log} .
echo '3572b024a694472e86e5ca6e86acc60581ce47c50455c92b115c492e4a08b0e8  effective.nml' | sha256sum -c -
grep -q '^RAR_QUMOND_HLLC_CELL_V1 310 8 13 0 397413 ' rank_12.log
git -C "$repo" show "$rev:provenance/tools/peak_parent_cfl.py" > cfl.py
sha256sum revision.txt job.sbatch cfl.py effective.nml rank_*.log "$src/artifacts.sha256" > inputs.sha256
/home/kjhan/miniconda3/bin/python -sB cfl.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json bounds.tsv > artifacts.sha256
echo CFL_BOUNDS_CHECKED > COMPLETE
