#!/bin/bash
#SBATCH --job-name=rar-1672-isophotes
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_isophotes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_isophotes_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=$1
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc1672_isophotes_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/ngc1672_isophotes.sbatch")
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/ngc1672_isophotes.py" >measure.py
git -C "$repo" show "$rev:provenance/results/ngc1672_s4g_free_profiles/profiles.sha256" >inputs.sha256
for band in 1 2; do for spacing in 2 6; do
    name=NGC1672.${band}fr${spacing}a_noclean_fin.dat
    cp "$project/data/mhongoose/dr3_s4g/$name" .
done; done
sha256sum --strict --status -c inputs.sha256
python3 -IB measure.py >summary.json
sha256sum job.sbatch measure.py revision.txt inputs.sha256 summary.json >artifacts.sha256
echo NGC1672_FREE_ISOPHOTES_VERIFIED >COMPLETE
