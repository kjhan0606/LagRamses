#!/bin/bash
#SBATCH --job-name=rar-inner-origins
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_inner_origins_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_inner_origins_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_inner_origins.sbatch)
src=$base/analysis/zoom_apertures_1804240
(cd "$src" && grep -Fxq ZOOM_PARENT_APERTURES_VERIFIED COMPLETE && sha256sum -c --strict --status artifacts.sha256 parents.sha256 inputs.sha256)
out=$base/analysis/zoom_inner_origins_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in zoom_aperture_counts zoom_inner_origins; do show "tools/$name.py" >"$name.py"; done
show results/zoom_disc_radii_1804507/ring_counts.csv >ring_counts.csv
parent=$base/runs/lcdm_z0_parent_direct_1271100
cat > parent.sha256 <<'EOF'
77a48cf3d3d565e218a5c4ae5b6e09a53027428099aa07ee409c70288d0fbd0e  output_00001/data_00001.h5
10ed5ac9cae1c536e665bc822ca37177149961c208cfd92ccded179896d6e54e  output_00002/data_00002.h5
c29a0672bc1999f8f339eedb9497c205d648c2d1a60ac90b6f1d1bf3614a766e  output_00003/data_00003.h5
EOF
(cd "$parent" && sha256sum --strict -c "$out/parent.sha256")
cd "$src"
/home/kjhan/miniconda3/bin/python -sB "$out/zoom_inner_origins.py" "$out"
cd "$out"
sha256sum *.py *.csv revision.txt job.sbatch parent.sha256 >artifacts.sha256
sha256sum -c --strict --status artifacts.sha256
touch COMPLETE
