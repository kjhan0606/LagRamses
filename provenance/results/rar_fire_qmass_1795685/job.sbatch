#!/bin/bash
#SBATCH --job-name=rar-fire-qmass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qmass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_qmass_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
[[ $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(show tools/rar_fire_qmass.sbatch)
out=$base/analysis/rar_fire_qmass_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 m11q particle masses, positions and photometric mass matching. No target spectra or simulation outputs. 1 GiB disk allowance.' >policy.txt
d=$base/analysis/rar_fire_beam_1795303
cmp "$d/inputs.sha256" <(show results/rar_fire_beam_1795303/inputs.sha256)
(cd "$d";sha256sum --strict --status -c inputs.sha256)
cp "$d"/{draws.npz,contract.json,stellar.csv} .
src=$base/analysis/rar_fire_qprobe_1795679
cmp "$src/artifacts.sha256" <(show results/rar_fire_qprobe_1795679/artifacts.sha256)
(cd "$src";grep -Fxq FIRE_Q_METADATA_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/{metadata.json,probe.py} .
cp "$src"/ranges.tsv probe.tsv
show tools/rar_fire_profile.py >census.py
show tools/rar_fire_qmass.py >mass.py
show tools/rar_fire_remote.py >remote.py
cmp remote.py "$src/remote.py"
echo m11q_res880 >name.txt
sha256sum name.txt metadata.json probe.tsv *.py *.csv draws.npz contract.json job.sbatch revision.txt policy.txt >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB mass.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum *.py job.sbatch inputs.sha256 revision.txt policy.txt progress.txt ranges.tsv metadata.json name.txt coverage.txt host.json enclosed.npz >artifacts.sha256
echo "FIRE_CORE_CLEAN_RADII m11q_res880 $(cat coverage.txt)" >COMPLETE
