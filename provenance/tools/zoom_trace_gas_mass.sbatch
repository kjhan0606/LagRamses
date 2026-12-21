#!/bin/bash
#SBATCH --job-name=rar-zoom-trace-mass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_gas_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_gas_mass_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
out=$base/analysis/zoom_trace_gas_mass_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
echo "$rev" >revision.txt
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_trace_gas_mass.sbatch")
git -C "$repo" show "$rev:provenance/tools/zoom_trace_gas_mass.py" >measure.py
l=$(git -C "$repo" show "$rev:provenance/results/peak_l_p3r_audit_1792203/parent.txt")
q=$base/runs/peak_birth_release_1791360/early
files=("$q/output_00001/data_00001.h5" "$l/continuous/output_00002/data_00002.h5")
for p in "${files[@]}"; do
 grep -F "  $p" "$base/analysis/qpp_particle_reader_1801576/inputs.sha256" | sha256sum --strict --status -c -
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u PYTHONPATH -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB measure.py "${files[@]}"
sha256sum job.sbatch revision.txt measure.py fractions.csv stellar_schema.json >artifacts.sha256
echo ZOOM_TRACE_MASS_VERIFIED >COMPLETE
