#!/bin/bash
#SBATCH --job-name=rar-ngc2403-soliton
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_matched_soliton_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_matched_soliton_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the science revision}
tool=provenance/tools/ngc2403_matched_soliton
cmp "$0" <(git -C "$repo" show "$rev:$tool.sbatch")
run=$base/analysis/ngc2403_matched_soliton_$SLURM_JOB_ID
mkdir "$run"
cd "$run"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' 'Fixed-source radial force analysis. Reads archived rings and halo parameters. No snapshots or backups.' > output_policy.txt
src=provenance/results/ngc2403_external_halo_1324385
git -C "$repo" archive "$rev" "$src/"{halo.csv,rings.csv,results.sha256} \
    provenance/tools/{ngc2403_matched_soliton,ngc2403_external_halo,ngc2403_radial_contrast}.py | tar -xf -
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/*.py "$src/"*.csv "$src/results.sha256" > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$tool.py" "$src" "$run"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 rings.csv comparison.json > artifacts.sha256
printf '%s\n' NGC2403_MATCHED_SOLITON_MEASURED > COMPLETE
