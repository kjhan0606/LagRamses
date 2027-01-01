#!/bin/bash
#SBATCH --job-name=rar-g451-stellar-sequence
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_sequence_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_sequence_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 3 && $1 =~ ^[0-9a-f]{40}$ && $2 =~ ^[1-9][0-9]*$ && $3 =~ ^[1-9][0-9]*$ && $2 != "$3" && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_stellar_sequence.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_stellar_sequence_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read two consecutive verified RAR outputs. No simulation runs, snapshots or backups.' >policy.txt
printf '%s\n' "$2 $3" >epochs.txt
for name in g451_stellar_sequence g451_stellar_history test_g451_stellar_history \
            g451_first_rar_observer g451_l13_history g451_z49_registration g451_rotation_extent \
            g451_population g451_live_header peak_qpp_p3_epoch zoom_stellar_groups ramses_snapshot_units; do
    show "tools/$name.py" >"$name.py"
done
sha256sum job.sbatch revision.txt policy.txt epochs.txt *.py >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_stellar_history >tests.txt 2>&1
"$py" -sB g451_stellar_sequence.py "$base" "$2" "$3" >sequence.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt epochs.txt inputs.sha256 tests.txt sequence.json >artifacts.sha256
echo G451_STELLAR_SEQUENCE_VERIFIED >COMPLETE
