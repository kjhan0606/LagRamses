#!/bin/bash
#SBATCH --job-name=rar-g451-site-strain
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:12:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_site_strain_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_site_strain_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=$1
[[ $# == 1 && $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show() { git -C "$repo" show "$revision:provenance/tools/$1"; }
cmp "$0" <(show g451_site_strain.sbatch)
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
out=$base/analysis/g451_site_strain_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$revision" >revision.txt
(( $(df -PB1 . | awk 'END {print $4}') > 1073741824 ))
echo 'Read G451 z39 and z29 only. No evolution, snapshots or backups.' >policy.txt
for name in g451_site_strain test_g451_site_strain g451_local_gas g451_well_history g451_gas_wells \
    ramses_snapshot_units lcdm_g205_spatial_refinement_z49 zoom_paired_ages; do
    show "$name.py" >"$name.py"
done
"$python" -sB -m unittest -v test_g451_site_strain >tests.log 2>&1
for epoch in 39 29; do
    id=1924435
    if [[ $epoch == 29 ]]; then id=1924440; fi
    src=$base/analysis/g451_local_gas_$id
    (cd "$src"; grep -Fxq "G451_LOCAL_GAS_VERIFIED $epoch" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 parents.sha256)
    sha256sum "$src"/{artifacts.sha256,parents.sha256,snapshots.txt,peaks.json.gz} >>parents.sha256
    cp "$src/snapshots.txt" "z$epoch.txt"
    while read -r model file; do
        [[ $(realpath "$file") == "$file" ]]
        (cd "$(dirname "$(dirname "$file")")"; sha256sum --strict --status -c checkpoint.sha256)
        stat -Lc '%n %i %s %y %z' "$file" >>before.txt
    done <"z$epoch.txt"
done
cp "$src/peaks.json.gz" .
sha256sum *.py peaks.json.gz >sources.sha256
"$python" -sB g451_site_strain.py
sha256sum --strict --status -c sources.sha256 parents.sha256
for epoch in 39 29; do
    while read -r model file; do stat -Lc '%n %i %s %y %z' "$file" >>after.txt; done <"z$epoch.txt"
done
cmp before.txt after.txt
sha256sum job.sbatch revision.txt sources.sha256 parents.sha256 before.txt after.txt policy.txt z*.txt tests.log strain.json >artifacts.sha256
echo G451_SITE_STRAIN_VERIFIED >COMPLETE
