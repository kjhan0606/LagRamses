#!/bin/bash
#SBATCH --job-name=rar-halo-cone-heights
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_cone_heights_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_halo_cone_heights_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_halo_cone_heights.sbatch")
out=$base/analysis/rar_halo_cone_heights_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/{ngc2403_fr02_periodic_boxes,rar_halo_cone,rar_halo_cone_heights}.py \
    provenance/results/rar_direction_1760527/rays/{sampled.npz,snapshots.json} \
    provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} |tar xf -
printf '%s\n' 'Fixed previously selected NGC 2403 radii and heights, 24 prescribed-source periodic field pairs with four gas heights, two stellar normalizations and three boxes/resolutions. No observational kinematics, simulation snapshot or backup.' > output_policy.txt
sha256sum job.sbatch revision.txt output_policy.txt provenance/tools/*.py \
    provenance/results/rar_direction_1760527/rays/{sampled.npz,snapshots.json} \
    provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} > inputs.sha256
sha256sum --status -c - <<'SUMS'
7392f5bf1f90a41573f98779346186489a78097e3bd474be0545ac301b7782ff  provenance/tools/ngc2403_fr02_periodic_boxes.py
194abc68bf3c4eef7f9accd519c4b4a3e88cc8ebfaa6d7904ad417ba9bf9e69b  provenance/results/rar_direction_1760527/rays/sampled.npz
e041eb1e22db9c1b39e58a7d08259f5f9bb4c5dc138ff314c590c03010a1dd2d  provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/hi_profile_code.dat
007e745db540161b701e924f3d66475721953a11010cfcd7c658e5a1e7eeb591  provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/source_contract.json
1cf451b8f9ff983ec083d332f7b4a32ea40ff803752e48e5d756328b297d89d3  provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/star_profile_code.dat
SUMS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB provenance/tools/rar_halo_cone_heights.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 summary.json profiles.json height_bounds.csv report.txt > artifacts.sha256
echo RAR_ORIENTATION_CONE_HEIGHTS_CHECKED > COMPLETE
