#!/bin/bash
#SBATCH --job-name=rar-star-reader
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qpp_particle_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qpp_particle_reader_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qpp_particle_reader.sbatch")
out=$base/analysis/qpp_particle_reader_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_epoch.py" >reader.py
p=/home/kjhan/miniconda3/bin/python
for branch in q l; do
    id=1793478
    if [[ $branch == l ]]; then id=1793479; fi
    dir=$base/runs/peak_qpp_p3_z84_${branch}_$id
    (cd "$dir"
     grep -Fxq "QPP_P3_Z84_VERIFIED $branch" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 full.sha256
     "$p" -IsB "$out/reader.py" "$branch" 160 > "$out/$branch.json"
     cmp "$out/$branch.json" stellar.json)
    sha256sum "$dir"/{full,artifacts}.sha256 >> inputs.sha256
done
q=$base/runs/peak_birth_release_1791360
l=$(git -C "$repo" show "$rev:provenance/results/peak_l_p3r_audit_1792203/parent.txt")
grep -Fxq BIRTH_RELEASE_MEASURED "$q/COMPLETE"
grep -Fxq NATIVE_MPI_RESTART_MEASURED_ONLY "$l/COMPLETE"
git -C "$repo" show "$rev:provenance/results/peak_l_p3r_audit_1792203/summary.json" >lcdm_ref.json
for file in "$q/early/output_00001/data_00001.h5" "$l"/{continuous,resume}/output_00002/data_00002.h5 "$q/summary.json"; do
    sha256sum "$file" >>inputs.sha256
done
"$p" -IsB reader.py --particles "$q/early/output_00001/data_00001.h5" >born_q.json
for mode in continuous resume; do
    "$p" -IsB reader.py --particles "$l/$mode/output_00002/data_00002.h5" >"born_l_$mode.json"
done
"$p" -sB - "$q/summary.json" <<'PY'
import json, math, sys
from types import SimpleNamespace
import numpy as np
from reader import check_prestellar
def read(p):
    with open(p) as f:
        return json.load(f)
q = read(sys.argv[1])["early"]
x = read("born_q.json")
assert x["active_stars"] == q["stars"][-1] > 0
assert math.isclose(x["active_stellar_mass_code"],q["star_mass"],rel_tol=1.e-10)
assert x["sinks"] == q["sinks"][-1]
l = read("lcdm_ref.json")
for name, count in zip(("continuous","resume"),l["final_counts"],strict=True):
    x = read("born_l_"+name+".json")
    assert x["active_stars"] == count > 0 and x["sinks"] == 1
    assert x["active_initial_stellar_mass_code"] >= x["active_stellar_mass_code"] > 0
class Particles(dict):
    attrs = {"npart_total":1, "nstar_tot":0}
p = Particles({k:np.zeros(1) for k in ("ptypep","identity","birth_epoch","mass","mp0")})
fixture = {"particles":p, "sinks":SimpleNamespace(attrs={"nsink":0})}
assert check_prestellar(fixture,1) == 1
p["birth_epoch"][0] = -0.5
try:
    check_prestellar(fixture,1)
except ValueError as ex:
    assert str(ex) == "checkpoint differs from the pre-stellar reference"
else:
    raise AssertionError("nonzero stored epoch escaped the pre-stellar check")
PY
sha256sum revision.txt inputs.sha256 reader.py *.json >artifacts.sha256
echo QPP_PARTICLE_READER_VERIFIED > COMPLETE
