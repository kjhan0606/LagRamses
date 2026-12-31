#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:18:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_fixed_force_native_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_fixed_force_native_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
pair=$base/analysis/g451_pair_update_1890162
(cd "$pair"
 grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 sources.sha256)
read -r stage lcdm snapshot extra <"$pair/snapshots.txt"
[[ $stage == step621 && $snapshot == "$base/runs/g451_step621_q_1804835/output_00004/data_00004.h5" &&
   -z $extra && -f $snapshot && ! -L $snapshot ]]
run=$(dirname "$(dirname "$snapshot")")
(cd "$run"; grep -Fxq 'G451_STEP621_VERIFIED q' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
out=$base/analysis/g451_fixed_force_native_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g451_rar_epoch g451_rar rar_zoom_matched_rar rar_zoom_force_convergence rar_zoom_source \
            rar_zoom_ring_forces analyze_qumond_spherical_reference rar_zoom_gas_rotation \
            zoom_stellar_groups ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
done
printf '%s\n' 'Read the saved G451 QUMOND snapshot and solve one 256 cubed cutout. No new simulation snapshots or backups.' >policy.txt
sha256sum "$pair/artifacts.sha256" "$run/checkpoint.sha256" >parents.sha256
sha256sum job.sbatch revision.txt policy.txt parents.sha256 *.py >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB - "$pair" "$snapshot" <<'PY' >native_check.json
import json
from pathlib import Path
import sys

from g451_rar_epoch import source_level
from rar_zoom_ring_forces import measure

pair = Path(sys.argv[1])
frame = json.loads((pair / "measurements.json").read_text())["centre_rings"]["q"]
tagged = frame["profiles"][frame["selections"]["tag"]]
report = json.loads((pair / "report.json").read_text())
a = report["models"]["q"]["aexp"]
box_kpc = 25_000 * a / .6736
level = source_level(box_kpc, 8., 128)
result = measure(Path(sys.argv[2]), [.5, 1., 2., 4., 8.], [0.],
                 tagged["xyz_box"], tagged["j_kpc_kms"], 64,
                 ideal_gas_systemic_kms=tagged["bulk_kms"], baryon_grid=(level+1, 256),
                 baryon_anchor_level=level, fixed_source_qumond=True)
assert len(result["rings"]) == 5 and result["baryon_source"]["mesh"] == 256
assert all("fixed_source_qumond_inward_median_m_s2" in r for r in result["rings"])
result.update(scope="Pre-stellar tagged gas frame for the native-reader and cutout test.")
print(json.dumps(result, indent=2, allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 parents.sha256 native_check.json >artifacts.sha256
echo G451_FIXED_FORCE_NATIVE_CHECK_VERIFIED >COMPLETE
