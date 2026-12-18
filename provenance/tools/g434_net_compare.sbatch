#!/bin/bash
#SBATCH --job-name=rar-g434-fluxcmp
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_net_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_net_compare_%j.err
set -Eeuo pipefail
umask 077
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_net_compare.sbatch")
mkdir "$base/analysis/g434_net_compare_$SLURM_JOB_ID"
cd "$base/analysis/g434_net_compare_$SLURM_JOB_ID"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py provenance/tools/g434_net_compare.py | tar -xf -
args=()
for run in g434_drift_mesh_1776152 g434_net_flux_1776180;do
    src=$base/runs/$run
    (cd "$src";test -s COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 fields.sha256)
    sha256sum "$src/artifacts.sha256" >> inputs.sha256
    args+=("$src")
done
sha256sum tests/*.py provenance/tools/*.py >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$PWD/tests" /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_net_compare.py "${args[@]}" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum summary.json comparison.csv inputs.sha256 revision.txt job.sbatch > artifacts.sha256
echo G434_NET_COMPARE_VERIFIED > COMPLETE
