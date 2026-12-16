#!/bin/bash
#SBATCH --job-name=rar-vwindow
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vwindow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vwindow_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_vwindow.sbatch")
parent=$base/analysis/rar_isoquad_1762046
cd "$parent"
grep -qx 9362444f99bd93a897b9e8d9f968a06d55985d39 revision.txt
grep -qx RAR_ISOLATED_QUAD_CHECKED COMPLETE
sha256sum --status -c inputs.sha256 artifacts.sha256
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
out=$base/analysis/rar_vwindow_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/rar_vwindow.py" > rar_vwindow.py
git -C "$repo" show "$rev:provenance/tools/rar_vscale.py" > rar_vscale.py
cp "$parent"/{selected.csv,isolated.csv,rar_isoquad.py} .
cmp rar_isoquad.py <(git -C "$repo" show "$rev:provenance/tools/rar_isoquad.py")
git -C "$repo" archive "$rev" -- \
    provenance/results/rar_direction_1760527/rays/snapshots.json \
    provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/{source_contract.json,star_profile_code.dat,hi_profile_code.dat} |tar xf -
sha256sum --status -c - <<'SUMS'
ca1e0134299445879692115f936f7b6930f9967b0f6a724304fa68aa05bac6a1  isolated.csv
3bc11c590e335fa28c1fc476cfd5355bcdb7cadf1982a756832332fd72de1951  selected.csv
f0e46235dca7e92785bddcdbcc6cf18b4b9b883f2095bd177eedb2bd8be30a33  provenance/results/rar_direction_1760527/rays/snapshots.json
e041eb1e22db9c1b39e58a7d08259f5f9bb4c5dc138ff314c590c03010a1dd2d  provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/hi_profile_code.dat
007e745db540161b701e924f3d66475721953a11010cfcd7c658e5a1e7eeb591  provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/source_contract.json
1cf451b8f9ff983ec083d332f7b4a32ea40ff803752e48e5d756328b297d89d3  provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/star_profile_code.dat
SUMS
grep '  isolated.csv$' "$parent/artifacts.sha256"|sha256sum --status -c -
sha256sum rar_vwindow.py rar_vscale.py rar_isoquad.py isolated.csv selected.csv > inputs.sha256
find provenance -type f -print0|sort -z|xargs -0 sha256sum >> inputs.sha256
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -IB -c 'import sys,numpy,scipy;print(sys.version,numpy.__version__,scipy.__version__)' > versions.txt
/home/kjhan/miniconda3/bin/python -Bs rar_vwindow.py |tee report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch versions.txt report.txt windows.csv bounds.csv > artifacts.sha256
echo RAR_VERTICAL_ANNULI_CHECKED > COMPLETE
