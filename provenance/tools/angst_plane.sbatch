#!/bin/bash
#SBATCH --job-name=rar-angst-plane
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_plane_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_plane_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
mode=${2:?}
case "$mode" in base|fine) ;; *) exit 2 ;; esac
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/angst_plane.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/angst_plane_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
meta=provenance/results/vla_angst_metadata
light=provenance/results/vla_angst_light_1763831
git -C "$repo" archive "$rev" provenance/tools/{vla_angst_metadata,vla_angst_light,angst_plane,angst_field,analyze_qumond_spherical_reference,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py "$meta"/{s4g_inputs,screen,s4g_geometry}.csv "$light"/{profiles.csv,beams.csv,artifacts.sha256,inputs.sha256} | tar -xf -
(cd "$light"; sha256sum -c --ignore-missing artifacts.sha256)
sha256sum -c --ignore-missing "$light/inputs.sha256"
cp "$light"/{profiles,beams}.csv .
star=provenance/results/angst_star_1763973
hi=provenance/results/angst_hi0_1763900
git -C "$repo" archive "$rev" "$star"/{stars.csv,artifacts.sha256} "$hi"/{maps.csv,calibration.csv,artifacts.sha256} | tar -xf -
for d in "$star" "$hi"; do (cd "$d"; sha256sum -c --ignore-missing artifacts.sha256); done
control=provenance/results/angst_mass_1763960
git -C "$repo" archive "$rev" "$control"/{masses.csv,artifacts.sha256} | tar -xf -
(cd "$control"; sha256sum -c --ignore-missing artifacts.sha256)

ref=provenance/results/angst_field_1763987
if test "$mode" = base; then ref=provenance/results/angst_field_1763985; fi
git -C "$repo" archive "$rev" "$ref"/{rays.npz,artifacts.sha256} | tar -xf -
(cd "$ref"; sha256sum -c --ignore-missing artifacts.sha256)
sha256sum "$ref"/rays.npz "$star"/artifacts.sha256 "$hi"/artifacts.sha256 "$control"/artifacts.sha256 "$meta"/*.csv "$light"/artifacts.sha256 profiles.csv beams.csv provenance/tools/*.py > parents.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$out/mpl"
echo "$mode" > mode.txt
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/angst_plane.py "$meta" "$root/data/vla_angst/s4g" "$root/data/vla_angst/hi_moment0_20261216" "$mode"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 fields.csv rays.npz planes.npz mode.txt > artifacts.sha256
echo ANGST_PLANE_COMPLETE > COMPLETE
