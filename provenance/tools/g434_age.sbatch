#!/bin/bash
#SBATCH --job-name=rar-clock-434
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_age_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_age_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
p=$base/runs/lcdm_g434_stellar_start_1752802/zoom
root=$base/runs/g434_age_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_age.sbatch")
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
(cd "$p"
 grep -Fxq G434_STELLAR_THREE_COMPLETE ../COMPLETE
 echo "a0846a8e2038641a5cd7b7a802238d605d9c9550fc777325a4f3432ed4e4a3f3  inputs.sha256"|sha256sum -c --status
 sha256sum -c --status artifacts.sha256
 grep "  ics/level_008/ic_deltab$" selected_inputs.sha256 |sed 's@ics/level_008/@ic8/@'|sha256sum -c --status)
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
cp "$p"/{run.log,audit.json,effective.nml,artifacts.sha256,inputs.sha256} .
sha256sum -c --status artifacts.sha256
head -c 56 "$p/ic8/ic_deltab" > header.bin
git -C "$repo" show "$1:provenance/tools/g434_elapsed.py" > g434_elapsed.py
/home/kjhan/miniconda3/bin/python -EB g434_elapsed.py > elapsed.json
sha256sum job.sbatch revision.txt header.bin g434_elapsed.py elapsed.json artifacts.sha256 > results.sha256
echo COMPLETE > COMPLETE
