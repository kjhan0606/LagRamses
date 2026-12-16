#!/bin/bash
#SBATCH --job-name=rar-q-mpi-fresh-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_fresh_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_fresh_audit_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
parent=$base/runs/qumond_mpi_stellar_$2
out=$base/analysis/qumond_mpi_fresh_audit_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$1" > revision.txt
printf '%s\n' "$parent" > simulation_path.txt
git -C "$repo" diff --quiet "$(cat "$parent/revision.txt")" "$1" -- amr bin patch
(cd "$parent"; sha256sum --status -c parents.sha256 inherited_objects.sha256)
git -C "$repo" archive "$1" -- tests/{check_qumond_mpi_sink,check_qumond_cosmo_step,check_grafic_zoom_reader}.py | tar -xf -
for n in 1 4; do
    grep -Fq 'Run completed' "$parent/ranks_$n/run/rank_0.log"
    test -z "$(find "$parent/ranks_$n/run" -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
done
sha256sum "$parent"/ranks_*/run/{effective.nml,rank_*.log,sink_step*.tsv,sinks_epoch*.tsv} > inputs.sha256
OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -Bs tests/check_qumond_mpi_sink.py "$parent" 8 fresh > summary.json
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 summary.json revision.txt simulation_path.txt job.sbatch tests/*.py > artifacts.sha256
echo RAR_QUMOND_MPI_FRESH_VERIFIED > COMPLETE
