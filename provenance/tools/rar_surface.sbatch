#!/bin/bash
#SBATCH --job-name=rar-surface
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_surface_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_surface_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_surface.sbatch")
out=$base/analysis/rar_surface_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/{ngc2403_fr02_periodic_boxes,rar_surface}.py \
    provenance/results/rar_vorder_1761004/heights/profiles.json \
    provenance/results/rar_direction_1760527/rays/{sampled.npz,snapshots.json} \
    provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} |tar xf -
find provenance -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
sha256sum --status -c - <<'SUMS'
a24107100b6db48700d8b524002f12209feea838aed602935adfb14ff9387f51  provenance/results/rar_vorder_1761004/heights/profiles.json
f0e46235dca7e92785bddcdbcc6cf18b4b9b883f2095bd177eedb2bd8be30a33  provenance/results/rar_direction_1760527/rays/snapshots.json
7392f5bf1f90a41573f98779346186489a78097e3bd474be0545ac301b7782ff  provenance/tools/ngc2403_fr02_periodic_boxes.py
194abc68bf3c4eef7f9accd519c4b4a3e88cc8ebfaa6d7904ad417ba9bf9e69b  provenance/results/rar_direction_1760527/rays/sampled.npz
e041eb1e22db9c1b39e58a7d08259f5f9bb4c5dc138ff314c590c03010a1dd2d  provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/hi_profile_code.dat
007e745db540161b701e924f3d66475721953a11010cfcd7c658e5a1e7eeb591  provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/source_contract.json
1cf451b8f9ff983ec083d332f7b4a32ea40ff803752e48e5d756328b297d89d3  provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/star_profile_code.dat
SUMS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/rar_surface.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt fields.npz > artifacts.sha256
echo RAR_VERTICAL_SURFACE_CHECKED > COMPLETE
