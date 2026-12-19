#!/bin/bash
#SBATCH --job-name=rar-qpp-fields
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_fields_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_fields_%j.err
set -Eeuo pipefail
module purge
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_fields.sbatch")
zoom=$base/peak_qpp_zoom_1790373
out=$base/peak_qpp_fields_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
free=$(df -B1 --output=avail . | tail -1)
budget=$((6*1024**3))
(( free > 2*budget ))
echo "GRAFIC chemistry and tracers for q_PP. No evolution, snapshots or backups. Budget=$budget free=$free" > output_policy.txt
(cd "$zoom"
 grep -Fxq PAIRED_QPP_L14_VERIFIED COMPLETE
 grep -Fxq b5b6c6112cfa9eb66a7df99e15dbd9e5bb6563e7 revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_qpp_zoom.sbatch")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256 products.sha256)
for name in peak_pilot_reader lcdm_g434_metal_layout peak_dual_mask;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
cp "$zoom"/{summary.json,clearance.json} .
sha256sum job.sbatch revision.txt *.py output_policy.txt summary.json clearance.json "$zoom"/{artifacts,products}.sha256 > inputs.sha256
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
mkdir q l
for branch in q l; do
    (cd "$branch"; "$py" -sB ../peak_pilot_reader.py "$zoom" "$branch" 14 q_PP)
done
cmp q/registration.json l/registration.json
ln -s ../l q/lcdm
for lev in {8..14}; do
    ln -s ic_refmap "q/ic$lev/ic_pvar_00014"
    cmp "l/ic$lev/ic_refmap" "l/ic$lev/ic_pvar_00013"
done
(cd q; "$py" -IsB ../peak_dual_mask.py inputs > ../masks.json)
"$py" -IsB - <<'PY'
import json
from pathlib import Path
import numpy as np
from scipy.io import FortranFile
summary=json.loads(Path("summary.json").read_text())
marked=json.loads(Path("masks.json").read_text())
assert summary["site"]=="q_PP" and len(marked)==7
for model in "ql":
    for level in range(8,15):
        folder=Path(model,f"ic{level}")
        expected=10 if model=="q" else 15
        files=list(folder.glob("ic_*"))
        assert len(files)==expected
        with (folder/"ic_refmap").open("rb") as stream:
            header=stream.read(56)
        for path in files:
            with path.open("rb") as stream:
                assert stream.read(56)==header
        assert marked[str(level)]["marked"]==summary["levels"][str(level)]["marked"]
size=sum(p.stat().st_size for p in Path(".").glob("?/ic*/ic_*") if not p.is_symlink())
assert 0 < size < 6*1024**3
with FortranFile("l/ic14/ic_deltab") as gas, FortranFile("l/ic14/ic_pvar_00013") as mask:
    h=gas.read_record(np.uint8)
    np.testing.assert_array_equal(h,mask.read_record(np.uint8))
    nx,ny,nz=h[:12].view("<i4")
    om,ol,h0,ob=h[32:].view("<f4").astype(float)
    np.testing.assert_allclose([om,ol,h0,ob],[.315,.685,67.36,.0493017],rtol=1.e-6)
    mass=0.
    for _ in range(nz):
        tag=mask.read_reals("<f4")
        delta=gas.read_reals("<f4").astype(float)
        assert tag.size==delta.size==nx*ny and np.isfinite(delta).all() and delta.min()>-1
        mass+=np.sum(tag*(1+delta))/8**14
Path("tag_mass.json").write_text(json.dumps(dict(materialized_field_bytes=size,
    q_fraction_of_cosmic_gas=marked["14"]["mass"],lcdm_fraction_of_cosmic_gas=mass,
    lcdm_fraction_of_total=mass*ob/om),indent=2,allow_nan=False)+"\n")
PY
sha256sum --strict --status -c inputs.sha256
sha256sum {l,q}/ic*/ic_* > fields.sha256
sha256sum inputs.sha256 job.sbatch revision.txt output_policy.txt fields.sha256 masks.json tag_mass.json \
    summary.json clearance.json {l,q}/registration.json l/matched.json l/selected_inputs.sha256 > artifacts.sha256
echo QPP_PAIRED_FIELDS_STAGED > COMPLETE
