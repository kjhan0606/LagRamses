#!/bin/bash
#SBATCH --job-name=rar-zoom-profiles
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_candidate_profiles_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_candidate_profiles_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONHOME PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
sample=${2:?stellar inventory sample}
case "$sample" in
    control) inventory_id=1805153 ;;
    g434_z39) inventory_id=1805155 ;;
    g451_z39) inventory_id=${3:?stellar inventory job}; [[ $inventory_id =~ ^[1-9][0-9]*$ ]] ;;
    g470_z39) inventory_id=1805210 ;;
    *) exit 2 ;;
esac
inventory="$base/analysis/zoom_stellar_inventory_$inventory_id"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_candidate_profiles.sbatch")
(cd "$inventory" && grep -Fxq "$sample STELLAR_INVENTORY_VERIFIED" COMPLETE && sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out="$base/analysis/zoom_candidate_profiles_${SLURM_JOB_ID:?}"
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for file in zoom_candidate_profiles rar_zoom_ring_forces rar_zoom_gas_rotation lcdm_g205_spatial_refinement_z49 ngc2403_radial_contrast ramses_snapshot_units; do
    git -C "$repo" show "$rev:provenance/tools/$file.py" >"$file.py"
done
sha256sum "$inventory"/{artifacts.sha256,catalogues.json} >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB zoom_candidate_profiles.py "$inventory/catalogues.json"
if [[ $sample == control ]]; then
    reference="$base/analysis/zoom_stellar_rings_1805335"
    (cd "$reference" && sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$reference/automatic.json" >>inputs.sha256
    "$py" -sB - "$reference/automatic.json" <<'PY'
import json
from pathlib import Path
import sys
from zoom_candidate_profiles import candidate, profile

empty = json.loads(Path("profiles.json").read_text())["control"]
assert all(v["status"] == "no_stars" for v in empty.values())
reference = json.loads(Path(sys.argv[1]).read_text())
group = reference["stellar_frame"]["group"]
snapshot = reference["snapshot"]
cat = dict(snapshot=snapshot, scale_factor=reference["scale_factor"],
           positive_mass_stars=group["stars"], groups=[group])
measured = candidate(cat)
assert measured["status"] == "candidate_profile" and len(measured["profile"]["rings"]) == 6
assert all("mean_vphi_km_s" in ring["gas"] for ring in measured["profile"]["rings"])
repeat = profile(snapshot, group, [10., 20., 40.], 32)
for current, archived in zip(repeat["rings"], reference["rings"], strict=True):
    for key in ("inward_force_median_m_s2","force_equivalent_speed_km_s","gas","distinct_leaf_cells"):
        assert current[key] == archived[key]
print("Verified empty catalogues and native stellar-frame profiles against archived rings.")
PY
fi
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 *.py profiles.json >artifacts.sha256
echo "$sample CANDIDATE_PROFILES_VERIFIED" >COMPLETE
