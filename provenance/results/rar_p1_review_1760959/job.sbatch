#!/bin/bash
#SBATCH --job-name=rar-p1-review
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_review_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_review_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_review.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
out=$base/analysis/rar_p1_review_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
file=${2:?package}
digest=${3:?sha256}
[[ "$file" =~ ^RAR_Paper_I_replay_[a-zA-Z0-9]+.zip$ ]]
[[ "$digest" =~ ^[a-f0-9]{64}$ ]]
cp "$root/artifacts/$file" .
echo "$digest  $file" > source.sha256
sha256sum --status -c source.sha256
export PYTHON=/home/kjhan/miniconda3/bin/python
"$PYTHON" -IB -m zipfile -e "$file" source
for f in check_tables.py rebuild.sh;do cmp "source/$f" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_$f");done
"$PYTHON" -IB -c 'import sys,numpy,scipy,matplotlib;print(sys.version,numpy.__version__,scipy.__version__,matplotlib.__version__)' > versions.txt
cmp source/stellar/rar_p1_stellar.py <(git -C "$repo" show "$rev:provenance/tools/rar_p1_stellar.py")
bash source/rebuild.sh trial > replay.log 2>&1
grep -Fxq 'Paper I. Four figures and eight tables verified.' replay.log
sha256sum --status -c source.sha256
grep -Fxq 'Paper I. Recovered both NGC 2403 grid fits.' replay.log
grep -Fxq 'Paper I. Recovered all correlation bounds and the unequal-correlation example.' replay.log
grep -Fxq 'Paper I. Recovered the NGC 7793 fields and halo assignments on four grids.' replay.log
sha256sum source.sha256 job.sbatch revision.txt versions.txt replay.log trial/tables.json trial/*.pdf trial/covariance/{verification.txt,bounds.csv,summary.json} trial/halo/{bounds.json,common.json} trial/stellar/{calibration.json,profiles.json,sensitivity.csv,summary.json} > artifacts.sha256
echo PAPER_I_REVIEWED > COMPLETE
