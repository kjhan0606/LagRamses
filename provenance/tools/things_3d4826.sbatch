#!/bin/bash
#SBATCH --job-name=rar-things_3d4826
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/things_3d4826_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/things_3d4826_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/things_3d4826.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/things_3d4826_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
options=()
if [[ $# -eq 2 && "$2" == --refine ]]; then options+=(--refine); fi
p=provenance/results
target=$p/things_meta_1764128
git -C "$repo" archive "$rev" provenance/tools/{things_3d4826,things_phangs4826,things_co4826,things_grav,tctr3351,angst_field,analyze_qumond_spherical_reference,ngc2403_external_halo,ngc2403_cpu512_radial_holdout,vla_angst_light,vla_angst_metadata}.py "$target"/{screen.csv,geometry.csv,artifacts.sha256} "$p"/things_hi_1764139/{summary.csv,pairs.csv,maps.csv,artifacts.sha256} "$p"/things_sky/sky.csv | tar -xf -
(cd "$target"; sha256sum -c --ignore-missing artifacts.sha256)
(cd "$p"/things_hi_1764139; sha256sum -c --ignore-missing artifacts.sha256)
git -C "$repo" archive "$rev" "$p"/things_light_1764163/{summary.csv,manifest.csv,pairs.csv,artifacts.sha256} "$p"/things_grav_{1764164,1764165}/{details.csv,artifacts.sha256} "$p"/things_joint_1764168/{ranges.csv,artifacts.sha256} | tar -xf -
for d in "$p"/things_{light_1764163,grav_1764164,grav_1764165,joint_1764168}; do
    (cd "$d"; sha256sum -c --ignore-missing artifacts.sha256)
done
co="$p/things_phangs4826_1764394"
git -C "$repo" archive "$rev" "$co"/{sources.csv,map_manifest.csv,artifacts.sha256} | tar -xf -
(cd "$co"; sha256sum -c --ignore-missing artifacts.sha256)
export MPLCONFIGDIR="$out/mpl"
sha256sum "$p"/*/*.csv provenance/tools/*.py > parents.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/things_3d4826.py /home/kjhan/BackUP/rar/data/things/s4g_20261216 /home/kjhan/BackUP/rar/data/things/independent_mom0_20261216 /home/kjhan/BackUP/rar/data/things/phangs4826_20261216 "${options[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 sources.csv details.csv summary.csv > artifacts.sha256
echo THINGS_3D4826_COMPLETE > COMPLETE
