#!/bin/bash
#SBATCH --job-name=rar-ddsfh
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddsfh_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddsfh_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddsfh.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddsfh_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ddsfh.py" > ddsfh.py
for entry in ddjointmass_1763220/fits.csv ddflarefit_1763421/fits_new.csv ddanchor_1763782/transfer.csv; do
    ref=provenance/results/${entry%/*}
    git -C "$repo" archive "$rev" "$ref/artifacts.sha256" "provenance/results/$entry" | tar -xf -
    (cd "$ref"; sha256sum -c --ignore-missing artifacts.sha256)
    sha256sum "$ref/artifacts.sha256" "provenance/results/$entry" >> parents.sha256
done
srun -n1 /home/kjhan/miniconda3/bin/python -IB ddsfh.py
sha256sum -c --status parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 ddsfh.py history.csv costs.csv > artifacts.sha256
echo DDSFH_COMPLETE > COMPLETE
