#!/bin/bash
#SBATCH --job-name=rar-mpi-shared-probe
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_mpi_shared_probe_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_mpi_shared_probe_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_mpi_shared_probe.sbatch")
out=$base/analysis/rar_mpi_shared_probe_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/rar_mpi_shared_probe.c" > probe.c
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so OMP_NUM_THREADS=1
mpiicx -O2 -Wall -Wextra probe.c -o probe
srun --mpi=pmi2 --ntasks="${SLURM_NTASKS:?}" --cpu-bind=cores ./probe > placement.txt
test "$(wc -l < placement.txt)" -eq "$SLURM_NTASKS"
awk -v count="$SLURM_NTASKS" 'BEGIN {expected=count*(count+1)/2}
    $1 !~ /^rank=[0-9]+$/ || $2 != "size="count || $4 != "sum="expected {exit 1}
    {split($1,a,"="); if (a[2] < 0 || a[2] >= count || seen[a[2]]++) exit 1}
    END {if (NR != count) exit 1}' placement.txt
awk '{print $1}' placement.txt | sort -u > ranks.txt
test "$(wc -l < ranks.txt)" -eq "$SLURM_NTASKS"
printf '%s\n' "allocated_nodes=${SLURM_JOB_NUM_NODES:?}" 'No simulation, snapshots, or backups.' > output_policy.txt
sha256sum job.sbatch revision.txt probe.c placement.txt ranks.txt output_policy.txt > artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo RAR_MPI_SHARED_PROBE_VERIFIED > COMPLETE
