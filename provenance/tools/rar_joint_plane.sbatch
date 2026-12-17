#!/bin/bash
#SBATCH --job-name=rar-joint-plane
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_joint_plane_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_joint_plane_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_joint_plane.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
out=$base/analysis/rar_joint_plane_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
for name in rar_joint_plane rar_isoquad rar_vwindow rar_vscale; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/rar_vwindow_1762117/isoquad/selected.csv" > selected.csv
git -C "$repo" archive "$rev" -- \
    provenance/results/rar_direction_1760527/rays/snapshots.json \
    provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} |tar xf -
sha256sum *.py selected.csv > inputs.sha256
sha256sum provenance/results/rar_direction_1760527/rays/snapshots.json \
    provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} >> inputs.sha256
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -Bs rar_joint_plane.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt fields.csv bounds.csv > artifacts.sha256
echo RAR_JOINT_PLANE_CHECKED > COMPLETE
