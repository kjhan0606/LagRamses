#!/bin/bash
#SBATCH --job-name=rar-dr1-alias
#SBATCH --ntasks=1
#SBATCH --partition=normal
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dr1_alias_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dr1_alias_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/wallaby_dr1_alias_audit.sbatch)
out=/gpfs/kjhan/RAR_QUMOND/analysis/dr1_alias_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for f in wallaby_dr1_aliases/aliases.csv wallaby_dr1_paper2_identity/{centers,kt_group_matches,crossmatch}.csv rar_feature_sample_20261203/centres.csv phangs_v4_annuli/sources.csv wallaby_dr2_morphology_inputs/morphology.csv vertico_viva37_inputs/geometry.tsv; do
    show "results/$f" >"${f##*/}"
    sha256sum "${f##*/}" >>inputs.sha256
done
show tools/wallaby_dr1_alias_audit.py >measure.py
srun /usr/bin/python3 -IB measure.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt measure.py inputs.sha256 overlap.csv >artifacts.sha256
echo DR1_ALIAS_MATCH_VERIFIED >COMPLETE
