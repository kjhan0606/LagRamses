#!/bin/bash
#SBATCH --job-name=rar-zoom-star-census
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_stellar_inventory_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_stellar_inventory_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
sample=${2:?sample}
case "$sample" in
    control) id=1804857 ;;
    g434_z39) id=1804929 ;;
    g451_z39) id=1804899 ;;
    g470_z39) id=${3:?mass inventory job}; [[ $id =~ ^[0-9]+$ ]] ;;
    *) exit 2 ;;
esac
parent=$base/analysis/zoom_mass_history_$id
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_stellar_inventory.sbatch")
(cd "$parent" && grep -Fxq "$sample MASS_HISTORY_VERIFIED" COMPLETE && sha256sum --strict --status -c artifacts.sha256 parents.sha256)
out=$base/analysis/zoom_stellar_inventory_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum "$parent"/{result.json,artifacts.sha256,parents.sha256} >inputs.sha256
for file in zoom_stellar_groups ramses_snapshot_units; do
    git -C "$repo" show "$rev:provenance/tools/$file.py" >"$file.py"
done
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB - "$parent" "$sample" <<'PY'
import json
import math
from pathlib import Path
import sys
from zoom_stellar_groups import measure

parent, sample = Path(sys.argv[1]), sys.argv[2]
mass = json.loads((parent/"result.json").read_text())
assert mass["sample"] == sample
phases = ("control",) if sample == "control" else ("step621","z39")
assert set(mass["outputs"]) == set(phases)
report = {}
for phase in phases:
    report[phase] = {}
    for model in ("l","q"):
        snapshot = parent/phase/model/"data_00001.h5"
        ref = mass["outputs"][phase]["models"][model]
        catalogue = measure(snapshot, 1., 1, kinematics=True)
        active = catalogue["positive_mass_stars"]
        assert active + catalogue["zero_mass_stars"] == ref["stars"]
        assert math.isclose(catalogue["scale_factor"],ref["aexp"],rel_tol=1.e-12)
        groups = catalogue.pop("groups")
        assert sum(g["stars"] for g in groups) == active
        total = math.fsum(g["stellar_mass_msun"] for g in groups)
        assert math.isclose(total,ref["box_stellar_msun"], rel_tol=1.e-10)
        catalogue.update(snapshot=str(snapshot.resolve()), total_stellar_msun=total,
                         isolated_stars=sum(g["stars"]==1 for g in groups),
                         groups=[g for g in groups if g["stars"]>=2])
        report[phase][model] = catalogue
        if sample=="control":
            assert ref["stars"]==0 and not groups
Path("catalogues.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt *.py catalogues.json >artifacts.sha256
echo "$sample STELLAR_INVENTORY_VERIFIED" >COMPLETE
