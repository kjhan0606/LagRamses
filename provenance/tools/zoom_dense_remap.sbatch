#!/bin/bash
#SBATCH --job-name=rar-dense-remap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:04:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_dense_remap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_dense_remap_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
parent=$base/runs/zoom_dense_energy_${2:?remap job}
grep -Fxq DENSE_AND_SMOOTH_REPLAY_VERIFIED "$parent/COMPLETE"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_dense_remap.sbatch")
out=$base/analysis/zoom_dense_remap_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
cp "$0" job.sbatch; echo "$rev" >revision.txt
for m in dense injection; do
    (cd "$parent/$m/run"; sha256sum -c --strict --status records.sha256 remap.sha256)
    cp "$parent/$m/run/remap.sha256" "$m.sha256"
done
git -C "$repo" show "$rev:provenance/tools/zoom_dense_remap.py" >zoom_dense_remap.py
env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB zoom_dense_remap.py "$parent" >result.json
sha256sum job.sbatch revision.txt zoom_dense_remap.py result.json dense.sha256 injection.sha256 >artifacts.sha256
echo REMAP_ENERGIES_MEASURED >COMPLETE
