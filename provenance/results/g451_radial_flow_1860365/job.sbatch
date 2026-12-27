#!/bin/bash
#SBATCH --job-name=rar-g451-flow
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_radial_flow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_radial_flow_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
[[ "$rev" =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_radial_flow.sbatch")
out=$base/analysis/g451_radial_flow_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_radial_flow zoom_paired_ages rar_zoom_ring_forces rar_zoom_gas_rotation \
    ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49 ramses_snapshot_units; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
for source in g451_region_history_1860287 g451_centre_rings_1860326; do
    prior=$base/analysis/$source
    marker=${source%_*}
    (cd "$prior"
     grep -Fxq "${marker^^}_VERIFIED" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    git -C "$repo" show "$rev:provenance/results/$source/artifacts.sha256" >"$source.sha256"
    cmp "$prior/artifacts.sha256" "$source.sha256"
done
for f in snapshots.txt region_history.json; do
    cp "$base/analysis/g451_region_history_1860287/$f" .
    grep -F "  $f" g451_region_history_1860287.sha256 | sha256sum --strict --status -c -
done
cp "$base/analysis/g451_centre_rings_1860326/centre_rings.json" .
grep -F '  centre_rings.json' g451_centre_rings_1860326.sha256 | sha256sum --strict --status -c -
cp "$base/analysis/g451_region_history_1860287/inputs.sha256" sources.sha256
while read -r stage l q; do
    for path in "$l" "$q"; do
        [[ "$path" == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 ]]
        (cd "$(dirname "$(dirname "$path")")"; sha256sum --strict --status -c checkpoint.sha256)
    done
done <snapshots.txt
sha256sum *.py job.sbatch revision.txt snapshots.txt sources.sha256 g451_*.sha256 *.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_radial_flow.py
sha256sum --strict --status -c inputs.sha256 sources.sha256
sha256sum inputs.sha256 spheres.json revision.txt job.sbatch >artifacts.sha256
echo G451_RADIAL_FLOW_VERIFIED >COMPLETE
