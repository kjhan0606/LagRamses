#!/bin/bash
#SBATCH --job-name=rar-g451-cfl-cost
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_cfl_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_cfl_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/g451_cfl_cost_$SLURM_JOB_ID
[[ $1 =~ ^[a-f0-9]{40}$ ]]
mkdir "$out"
cd "$out"
for name in cost.py l.info q.info l.nml q.nml rates.json live.json job.sbatch objects.sha256;do
  git -C "$repo" show "$1:provenance/results/g451_late_cfl/$name" >"$name"
done
cmp "$0" job.sbatch
echo "$1" >revision.txt
sha256sum *.py *.info *.nml *.json *.sbatch revision.txt objects.sha256 >inputs.sha256
sha256sum --strict --quiet -c objects.sha256
/home/kjhan/miniconda3/bin/python -IsB cost.py
sha256sum --strict --quiet -c inputs.sha256
sha256sum inputs.sha256 cost.csv >artifacts.sha256
echo G451_CFL_VERIFIED >COMPLETE
