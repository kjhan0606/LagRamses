#!/bin/bash
#SBATCH --job-name=rar-g434-q279-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_q279_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_q279_audit_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
ref=$base/runs/qumond_g434_sources_1765640
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_q279_audit.sbatch)
d=$base/analysis/g434_q279_audit_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo 'Read-only failed-step audit. No evolution, no dump or backup. Allow 1 GiB.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/astra_g434_recovery_check.py >check.py
show tools/g434_q279_audit.py >audit.py
show results/g434_q276_1793793/checkpoint.sha256 >checkpoint.sha256
show results/g434_q276_1793793/summary.json >saved.json
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py | tar xf -
sha256sum "$ref"/rank_{0..15}.log "$ref"/inputs.sha256 tests/*.py >sources.sha256
(cd "$ref"
 echo '63da3b16a47557c278256839b125a93bd47d5a7509255597cc73f4e447f67cb5  inputs.sha256' | sha256sum --strict --status -c -
 sha256sum --strict --status -c inputs.sha256 parents.sha256)
sha256sum --strict --status -c checkpoint.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB -c 'import sys;sys.path.insert(0,".");import audit'
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt policy.txt audit.py check.py saved.json checkpoint.sha256 sources.sha256 candidate.json reference.json failure.json >artifacts.sha256
echo G434_Q276_DIAGNOSTIC_INPUT_ONLY >COMPLETE
