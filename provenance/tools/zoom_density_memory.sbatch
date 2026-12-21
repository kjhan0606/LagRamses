#!/bin/bash
#SBATCH --job-name=rar-zoom-density-memory
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_density_memory_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_density_memory_%j.err
set -Eeuo pipefail
umask 077
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
d=/gpfs/kjhan/RAR_QUMOND/analysis/zoom_density_memory_$SLURM_JOB_ID
mkdir "$d"; cd "$d"
rev=$1
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_density_memory.sbatch")
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/zoom_density_memory.py" >zoom_density_memory.py
for pair in control_1802154 control_z84_1802202; do
    parent=provenance/results/zoom_trace_growth_$pair
    dir=/gpfs/kjhan/RAR_QUMOND/analysis/zoom_trace_growth_$pair
    (cd "$dir"; cmp artifacts.sha256 <(git -C "$repo" show "$rev:$parent/artifacts.sha256")
     sha256sum --strict --status -c artifacts.sha256 selection.sha256)
    sha256sum "$dir"/{growth.json,cells.csv,selection.sha256} >> inputs.sha256
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_density_memory.py "$dir" >"$pair.json"
done
sha256sum job.sbatch revision.txt zoom_density_memory.py inputs.sha256 control*.json >artifacts.sha256
echo DENSITY_MEMORY_VERIFIED >COMPLETE
