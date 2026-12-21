#!/bin/bash
#SBATCH --job-name=rar-next-checkpoint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_outlook_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_outlook_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
dir=$root/analysis/zoom_outlook_$SLURM_JOB_ID
mkdir "$dir"
cd "$dir"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_checkpoint_outlook.sbatch")
git -C "$repo" show "$rev:provenance/tools/zoom_checkpoint_outlook.py" >measure.py
for run in peak_split_1796620 peak_qpp_p3_z71_q_1793734 peak_qpp_p3_z71_l_1793735; do
    src=$root/runs/$run
    echo "$src" >>runs.txt
    sha256sum "$src"/{effective.nml,output_00002/COMPLETE,output_00002/info_00002.txt} >>inputs.sha256
done
date -Is >sampled_at.txt
sacct -XP -j 1796620,1793734,1793735 --format=JobIDRaw,State,ElapsedRaw,TimelimitRaw >accounting.txt
srun /home/kjhan/miniconda3/bin/python -IsB measure.py >forecast.json
sha256sum --strict --status -c inputs.sha256
sha256sum accounting.txt sampled_at.txt revision.txt job.sbatch measure.py runs.txt inputs.sha256 forecast.json *.csv >artifacts.sha256
echo CHECKPOINT_OUTLOOK_MEASURED >COMPLETE
