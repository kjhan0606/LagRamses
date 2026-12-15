#!/bin/bash
#SBATCH --job-name=rar-g434-replay
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_adaptive_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_adaptive_replay_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
root=/gpfs/kjhan/RAR_QUMOND/analysis/g434_adaptive_replay_$SLURM_JOB_ID
test "$(git -C "$repo" rev-parse "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/g434_adaptive_replay.sbatch")
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" archive "$1" 'provenance/tools/*.py' provenance/results/{g434_cool13_1752272/adaptive/run.log.gz,lcdm_g434_stellar_start_1752802/zoom,lcdm_g434_stellar_start_1752536/recheck_1752793/audit.json} |tar -x
sha256sum job.sbatch revision.txt provenance/tools/*.py provenance/results/*/*/* > inputs.sha256
(cd provenance/tools; /home/kjhan/miniconda3/bin/python -EB -m unittest -v test_g434_stellar_history test_g434_adaptive_history) > replay.log 2>&1
sha256sum -c --status inputs.sha256
sha256sum replay.log inputs.sha256 > results.sha256
echo COMPLETE > COMPLETE
