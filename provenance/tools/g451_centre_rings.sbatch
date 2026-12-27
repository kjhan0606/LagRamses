#!/bin/bash
#SBATCH --job-name=rar-g451-centres
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_centre_rings_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_centre_rings_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
[[ "$rev" =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_centre_rings.sbatch")
out=$base/analysis/g451_centre_rings_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
for f in g451_centre_rings g451_gas_report rar_zoom_ring_forces rar_zoom_gas_rotation \
    ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49 ramses_snapshot_units \
    zoom_tag_spin lcdm_g434_trace_density; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
prior=$base/analysis/g451_region_history_1860287
(cd "$prior"
 grep -Fxq G451_REGION_HISTORY_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for f in region_history.json snapshots.txt inputs.sha256 artifacts.sha256; do
    git -C "$repo" show "$rev:provenance/results/g451_region_history_1860287/$f" >"parent_$f"
    cmp "$prior/$f" "parent_$f"
done
mv parent_snapshots.txt snapshots.txt
mv parent_region_history.json region_history.json
for stage in epoch resume extend; do
    git -C "$repo" show "$rev:provenance/results/g451_followup_rings_1858863/$stage-report.json" >"$stage-report.json"
done
while read -r stage l q; do
    for path in "$l" "$q"; do
        [[ "$path" == "$base"/runs/g451_"$stage"_*/output_*/data_*.h5 ]]
        (cd "$(dirname "$(dirname "$path")")"; sha256sum --strict --status -c checkpoint.sha256)
    done
done <snapshots.txt
sha256sum *.py job.sbatch revision.txt snapshots.txt parent_*.sha256 *.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_centre_rings.py
sha256sum --strict --status -c inputs.sha256 parent_inputs.sha256
sha256sum inputs.sha256 centre_rings.json revision.txt job.sbatch >artifacts.sha256
echo G451_CENTRE_RINGS_VERIFIED >COMPLETE
