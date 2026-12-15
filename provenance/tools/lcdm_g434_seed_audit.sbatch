#!/bin/bash
#SBATCH --job-name=rar-bh-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_audit_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
raw=$base/runs/g434_seed_pair_1752764
root=$base/runs/g434_seed_audit_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/lcdm_g434_seed_audit.sbatch")
(cd "$raw"
 echo '88499c2d1531519b1bdbaab186229302943246faeb209837d3c3601ec1645eeb  artifacts.sha256' |sha256sum -c --status
 sha256sum -c --status artifacts.sha256
 sha256sum -c --status inputs.sha256)
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" archive "$1" tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py |tar -x
git -C "$repo" show "$1:provenance/tools/lcdm_g434_seed_audit.py" > tests/audit.py
OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -EB tests/audit.py "$raw" > audit.json
sha256sum job.sbatch revision.txt audit.json tests/*.py > results.sha256
echo SEED_AUDIT_COMPLETE > COMPLETE
