#!/bin/bash
#SBATCH --job-name=rar-site-heat
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_site_heat_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_site_heat_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=$base/analysis/peak_parent_locate_1774453
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_parent_site_heat.sbatch")
out=$base/analysis/peak_parent_site_heat_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
(cd "$src";grep -Fxq SITE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src/site.json" .
parents=(n:1773595)
case "$2" in
    control) ;;
    pair) parents+=(q:1773594) ;;
    minmod) [[ $3 =~ ^[0-9]+$ ]]; parents=(n:minmod_$3 q:minmod_1774530) ;;
    *) exit 2 ;;
esac
git -C "$repo" archive "$1" provenance/tools/{peak_parent_site_heat,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum site.json provenance/tools/*.py > inputs.sha256
for parent in "${parents[@]}";do
    key=${parent%:*}
    ln -s "$base/runs/peak_parent_${key}epoch_${parent#*:}" "$key"
    if [[ $2 == minmod ]];then grep -Fxq ' slope_type=1' "$key/effective.nml";fi
    (cd "$key"; grep -Fxq "${key^^}100_EPOCH_VERIFIED" COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    for f in ic_deltab ic_velbx ic_velby ic_velbz;do cmp "$src/ic8/$f" "$key/ic8/$f";done
    sha256sum "$key"/{summary.json,output_00001/{data_00001.h5,info_00001.txt}} >> inputs.sha256
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_parent_site_heat.py > summary.json
if [[ $2 != control ]]; then grep -q '"q":' summary.json;fi
sha256sum -c --strict --status inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json site.json > artifacts.sha256
echo SITE_HEAT_VERIFIED > COMPLETE
