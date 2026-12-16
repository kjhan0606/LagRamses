#!/bin/bash
#SBATCH --job-name=rar-q-mpi-audit
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_evolution_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_evolution_replay_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=$1
parent=$2
[[ "$parent" =~ ^[0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_mpi_evolution_replay.sbatch")
source=$base/runs/qumond_mpi_evolution_$parent
free=$(df -B1 --output=avail "$base" |tail -1)
test "$free" -gt 67108864
out=$base/analysis/qumond_mpi_evolution_replay_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
printf 'Read completed gas runs, no evolution, snapshots or backups. Compact data under 64 MiB. Free bytes %s.\n' "$free" > storage.txt
(cd "$source"; sha256sum --status -c inputs.sha256 parents.sha256 linked_objects.sha256)
sha256sum "$source/inputs.sha256" "$source/parents.sha256" "$source/linked_objects.sha256" > parent.sha256
for case in fixed_1 fixed_4 adaptive_1 adaptive_4; do
    grep -Fq 'Run completed' "$source/$case/run.log"
    sha256sum "$source/$case/"{effective.nml,run.log,composite_*_leaf.tsv,gravity_kicks_*.tsv} >> parent.sha256
done
sha256sum "$source"/adaptive_*/gas_regrid_*.tsv >> parent.sha256
cp "$source/tests/"{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py} .
git -C "$repo" show "$revision:tests/check_qumond_mpi_evolution.py" > check_qumond_mpi_evolution.py
sha256sum *.py revision.txt job.sbatch storage.txt parent.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONOPTIMIZE
srun --mpi=pmi2 --cpu-bind=cores /home/kjhan/miniconda3/bin/python -Bs \
    check_qumond_mpi_evolution.py "$source" | tee summary.json
sha256sum --status -c inputs.sha256 parent.sha256
sha256sum summary.json inputs.sha256 > artifacts.sha256
echo QUMOND_MPI_EVOLUTION_VERIFIED > COMPLETE
