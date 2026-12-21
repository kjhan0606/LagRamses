#!/bin/bash
#SBATCH --job-name=rar-1672-beam-shape
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_beam_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_beam_shape_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
parent=provenance/results/ngc1672_common_disc_1802177_1802178
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc1672_beam_shape_$SLURM_JOB_ID
rev=${1:?source revision}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/ngc1672_beam_shape.sbatch")
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/ngc1672_beam_shape.py" > measure.py
for id in 1802177 1802178; do
    mkdir "$id"
    (cd "$id"
     git -C "$repo" show "$rev:$parent/$id/profile.json" >profile.json
     git -C "$repo" show "$rev:$parent/$id/artifacts.sha256" | awk '$2=="profile.json"' >profile.sha256
     sha256sum --strict --quiet -c profile.sha256)
done
python3 -IB measure.py {1802177,1802178}/profile.json >shape.json
sha256sum job.sbatch measure.py revision.txt {1802177,1802178}/{profile.json,profile.sha256} shape.json >artifacts.sha256
echo NGC1672_BEAM_SHAPE_VERIFIED >COMPLETE
