#!/bin/bash
#SBATCH --job-name=rar-dwarf-plan
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_plan_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_plan_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
n=$2
case "$n" in
  256) id=1779022 ;;
  512) id=${3:-1779023}; regions_id=${4:-1774175}; aperture_id=${5:-1774176}
       [[ $id =~ ^[0-9]+$ && $regions_id =~ ^[0-9]+$ && $aperture_id =~ ^[0-9]+$ ]] ;;
  *) exit 1 ;;
esac
screen=$base/analysis/dwarf_zoom_screen_$id
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_plan.sbatch")
d=$base/analysis/dwarf_plan_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
export MPLCONFIGDIR=$d/mpl
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read only the dwarf screen and geometry. No IC generation or snapshots. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
grep -Fxq "DWARF_SCREEN_VERIFIED $n" "$screen/COMPLETE"
(cd "$screen";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
if [[ $n == 256 ]];then
    cmp "$screen/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_zoom_screen_1779022/artifacts.sha256")
    ln -s "$base/initial_conditions/g973_tf9_1794390/g973" cache
else
    test "$(realpath "$screen/regions")" = "$base/analysis/dwarf_zoom_regions_$regions_id/products"
    test "$(realpath "$screen/aperture")" = "$base/analysis/dwarf_aperture_$aperture_id/products"
fi
for name in regions aperture; do
    root=$(dirname "$(realpath "$screen/$name")")
    (cd "$root";sha256sum --strict --status -c artifacts.sha256)
    ln -s "$root/products" "$name"
done
cp "$screen/screen.csv" .
for tool in dwarf_plan dwarf_aperture ddo133_particleforce ngc2403_external_halo ngc2403_cpu512_radial_holdout;do
    git -C "$repo" show "$rev:provenance/tools/$tool.py" >"$tool.py"
done
sha256sum *.py "$screen"/{artifacts.sha256,revision.txt,COMPLETE} screen.csv regions/regions.json aperture/intervals.csv >inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB dwarf_plan.py "$n"
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt policy.txt dwarf_plan.py plan.json screen.csv >artifacts.sha256
echo "DWARF_GEOMETRY_$n" >COMPLETE
