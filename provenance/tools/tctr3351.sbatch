#!/bin/bash
#SBATCH --job-name=rar-tctr3351
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/tctr3351_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/tctr3351_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/tctr3351.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/tctr3351_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
target=$p/things_meta_1764128
git -C "$repo" archive "$rev" provenance/tools/{tctr3351,angst_field,analyze_qumond_spherical_reference,ngc2403_external_halo,ngc2403_cpu512_radial_holdout,things_grav,vla_angst_light,vla_angst_metadata}.py "$target"/{screen.csv,geometry.csv,artifacts.sha256} "$p"/things_hi_1764139/{summary.csv,pairs.csv,maps.csv,artifacts.sha256} "$p"/things_sky/sky.csv | tar -xf -
(cd "$target"; sha256sum -c --ignore-missing artifacts.sha256)
(cd "$p"/things_hi_1764139; sha256sum -c --ignore-missing artifacts.sha256)
git -C "$repo" archive "$rev" "$p"/things_light_1764163/{summary.csv,manifest.csv,pairs.csv,artifacts.sha256} "$p"/things_grav_{1764164,1764165}/{details.csv,artifacts.sha256} "$p"/things_joint_1764168/{ranges.csv,artifacts.sha256} | tar -xf -
for d in "$p"/things_{light_1764163,grav_1764164,grav_1764165,joint_1764168}; do
    (cd "$d"; sha256sum -c --ignore-missing artifacts.sha256)
done
co=$p/tco3351_1764207
git -C "$repo" archive "$rev" "$co"/{maps.csv,artifacts.sha256} | tar -xf -
(cd "$co"; sha256sum -c --ignore-missing artifacts.sha256)
export MPLCONFIGDIR="$out/mpl"
sha256sum "$p"/*/*.csv provenance/tools/*.py > parents.sha256
for d in "$p"/tfield3351_{1764225,1764226,1764227}; do
    git -C "$repo" archive "$rev" "$d"/{bends.csv,forces.npz,artifacts.sha256} | tar -xf -
    (cd "$d"; sha256sum -c --ignore-missing artifacts.sha256)
    sha256sum "$d"/{bends.csv,forces.npz} >> parents.sha256
done
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/tctr3351.py /home/kjhan/BackUP/rar/data/things/s4g_20261216 /home/kjhan/BackUP/rar/data/things/independent_mom0_20261216 /home/kjhan/BackUP/rar/data/things/co3351_20261216
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 sources.csv intervals.csv > artifacts.sha256
echo TCTR3351_COMPLETE > COMPLETE
