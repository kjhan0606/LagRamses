#!/bin/bash
#SBATCH --job-name=rar-ic1954-three-rings
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_blind_ring_separation_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_blind_ring_separation_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
analysis=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
script=provenance/tools/ic1954_blind_ring_separation
cmp "$0" <(git -C "$repo" show "$rev:$script.sbatch")
out=$analysis/ic1954_blind_ring_separation_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:$script.py" > analyze.py
table=()
for job in 1765710 1765752; do
    prior=$analysis/ic1954_blind_$job
    (cd "$prior"; test -s COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    table+=("$prior/predictions/predictions.csv")
done
printf '%s\n' 'Read two fixed photometric prediction tables. No observation velocities, simulations or dumps.' > output_policy.txt
sha256sum analyze.py job.sbatch revision.txt output_policy.txt "${table[@]}" > inputs.sha256
env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python -sB analyze.py "${table[@]}" > separation.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 separation.json > artifacts.sha256
printf 'IC1954_BLIND_THREE_RING_SEPARATION_VERIFIED\n' > COMPLETE
