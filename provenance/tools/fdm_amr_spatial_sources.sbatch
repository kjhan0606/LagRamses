#!/bin/bash
#SBATCH --job-name=rar-fdm-spatial-sources
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_sources_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_sources_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
spatial=$base/runs/fdm_amr_spatial_1766018
temporal=$base/runs/fdm_amr_temporal_1765993
reference=$base/runs/fdm_amr_interface_1765919
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_spatial_sources.sbatch")
for input in "$spatial" "$temporal" "$reference"; do
    (cd "$input" && sha256sum --strict --status -c artifacts.sha256)
done
( cd "$spatial" && grep -Fxq FDM_AMR_SPATIAL_MEASURED COMPLETE )
root=$base/runs/fdm_amr_sources_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/check_fdm_clock.py \
    provenance/tools/{fdm_amr_interface,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
sha256sum "$spatial"/{convergence.json,artifacts.sha256} "$temporal/artifacts.sha256" "$reference/artifacts.sha256" \
    job.sbatch revision.txt tests/*.py provenance/tools/*.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" provenance/tools/fdm_amr_interface.py "$spatial" 0.0101 --spatial --sources > sources.json
"${py[@]}" - "$spatial/convergence.json" <<'PY'
import json
from pathlib import Path
import sys
old = json.loads(Path(sys.argv[1]).read_text())
new = json.loads(Path("sources.json").read_text())
for band in new["comparisons"].values():
    del band["sources"]
if old != new:
    raise ValueError("Source attribution did not preserve the archived spatial comparison")
PY
sha256sum --strict --status -c inputs.sha256
sha256sum sources.json inputs.sha256 > artifacts.sha256
echo FDM_AMR_SPATIAL_SOURCES_MEASURED > COMPLETE
