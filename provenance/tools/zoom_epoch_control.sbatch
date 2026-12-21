#!/bin/bash
#SBATCH --job-name=rar-epoch-control
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_epoch_control_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_epoch_control_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_epoch_control.sbatch")
out=$base/analysis/zoom_epoch_control_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in zoom_epoch peak_qpp_p3_epoch g451_reader_inputs lcdm_g434_metal_layout peak_r2_capacity lcdm_g434_trace_density; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
done
git -C "$repo" show "$rev:provenance/results/qpp_birth_census_z84_1801550/census.json" >census.json
baseline=$base/analysis/zoom_first_mass_1801833
py=/home/kjhan/miniconda3/bin/python
for m in q l; do
    if [[ $m == q ]]; then id=1793478; donor=1793174; else id=1793479; donor=1793175; fi
    prior=$base/runs/peak_qpp_p3_z84_${m}_$id
    donor=$base/runs/peak_qpp_p3_epoch_${m}_$donor
    (cd "$prior"; grep -Fxq "QPP_P3_Z84_VERIFIED $m" COMPLETE; grep ' output_00002/' full.sha256 | sha256sum --strict --status -c -)
    sha256sum "$prior/full.sha256" "$baseline/$m.json" "$donor/effective.nml" >>sources.sha256
    "$py" -sB zoom_epoch.py measure "$m" "$prior/output_00002/data_00002.h5" --cap 22 --target 0.011699877790578905 >"$m.json"
    mkdir "$m"
    (cd "$m"; cp "$baseline/$m.json" initial.json; cp initial.json control.json
     PYTHONPATH=.. "$py" -sB -c 'import sys; from pathlib import Path; from g451_reader_inputs import deck; Path("effective.nml").write_text(deck(Path(sys.argv[1]),sys.argv[2]))' "$donor/effective.nml" "$m"
     "$py" -sB ../zoom_epoch.py prepare "$m" "$donor/output_00001/data_00001.h5" --partner ../q.json >policy.json)
done
"$py" -IsB - <<'PY'
import json, math
from pathlib import Path
for ref in json.loads(Path("census.json").read_text()):
    row = json.loads(Path(ref["model"]+".json").read_text())
    assert row["leaves"] == sum(x["leaves"] for x in ref["levels"])
    assert row["tagged_leaves"] == sum(x["masked"] for x in ref["levels"])
    assert math.isclose(row["peak_tagged_hydrogen_cm3"],ref["masked_peak_nH"],rel_tol=1.e-5)
    assert row["active_stars"] == row["sinks"] == 0
PY
sha256sum job.sbatch revision.txt sources.sha256 {q,l}.json {q,l}/{effective.nml,policy.json} census.json *.py >artifacts.sha256
echo ZOOM_EPOCH_CONTROL_VERIFIED >COMPLETE
