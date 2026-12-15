#!/bin/bash
#SBATCH --job-name=rar-skyangle
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_skyangle_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_skyangle_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_skyangle.sbatch")
out=$base/analysis/rar_skyangle_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 134217728
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" -- provenance/tools/{rar_skyangle,rar_raydir,rar_direction,ngc2403_lagr_rar,ngc2403_vertical,rar_zoom_spherical}.py |tar xf -
src=$base/analysis/rar_direction_1760515
(cd "$src";grep -Fxq 28d0750166efe259be50bc1bdb0b5e27d313494a revision.txt;grep -Fxq RAR_OFF_PLANE_CHECKED COMPLETE
 sha256sum --status -c inputs.sha256 artifacts.sha256)
cp "$src"/{directions,bounds}.csv .
export MPLCONFIGDIR="$out/mpl"
find provenance directions.csv bounds.csv -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -Bs provenance/tools/rar_skyangle.py | tee summary.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.txt force_direction.pdf force_direction.png envelope.csv > artifacts.sha256
echo RAR_SKYANGLE_CHECKED > COMPLETE
