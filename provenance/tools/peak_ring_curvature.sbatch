#!/bin/bash
#SBATCH --job-name=rar-ring-curve
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_curvature_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ring_curvature_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_ring_curvature.sbatch)
out=$base/analysis/peak_ring_curvature_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
echo "Read only the two archived circular force tables. No simulation or dumps." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/peak_ring_curvature.py >task.py
sha256sum job.sbatch revision.txt task.py policy.txt >inputs.sha256
for step in 8 160;do
    if [[ $step = 8 ]];then id=1797908;else id=1797909;fi
    d=peak_ring_mesh_$id
    ln -s "$base/analysis/$d" "$step"
    (cd "$step";grep -Fxq "RING_MESH_VERIFIED $step" COMPLETE
     cmp artifacts.sha256 <(show results/$d/artifacts.sha256)
     sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$step"/{artifacts.sha256,summary.json,rings.npz} >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json task.py >artifacts.sha256
echo CURVATURE_VERIFIED >COMPLETE
