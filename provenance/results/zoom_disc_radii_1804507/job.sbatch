#!/bin/bash
#SBATCH --job-name=rar-zoom-disc-radii
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_disc_radii_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_disc_radii_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
out=$base/zoom_disc_radii_$SLURM_JOB_ID
rev=$1
distance=${2:-5.2}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
mkdir "$out"
cd "$out"
trap 'touch "$out/FAILED"' ERR
cp "$0" job.sbatch
cmp job.sbatch <(show tools/zoom_rotation_apertures.sbatch)
echo "$rev" >revision.txt
echo "$distance" >ddo47_distance_mpc.txt
for p in zoom_rotation_apertures zoom_aperture_counts; do show "tools/$p.py" >"$p.py"; done
show results/ddo47_outer_1756508/0/products/rings.csv >DDO47.csv
show results/ngc1744_annulus_1757684/products/rings.csv >NGC1744.csv
cp "$root/data/sparc/MassModels_Lelli2016c.mrt" sparc.mrt
echo '9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c  sparc.mrt' | sha256sum --strict --status -c
src=$base/zoom_apertures_1804240
(cd "$src" && grep -Fxq ZOOM_PARENT_APERTURES_VERIFIED COMPLETE && sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
sha256sum "$src"/{inputs,parents,artifacts}.sha256 >parents.sha256
sha256sum *.py *csv sparc.mrt ddo47_distance_mpc.txt revision.txt job.sbatch parents.sha256 >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$src"
srun env -u PYTHONPATH -u PYTHONOPTIMIZE -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB "$out/zoom_rotation_apertures.py" "$out" --ddo47-distance-mpc "$distance"
cd "$out"
sha256sum --strict --status -c inputs.sha256
sha256sum *.py ring_counts.csv inputs.sha256 parents.sha256 job.sbatch revision.txt >artifacts.sha256
echo ZOOM_ROTATION_APERTURES_VERIFIED >COMPLETE
