#!/bin/bash
#SBATCH --job-name=rar-ref-mask
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_mask_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_reference_mask_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/peak_reference_mask.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/peak_reference_mask_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
cp "$0" job.sbatch
echo "$revision" > revision.txt
ln -s "$base/runs/peak_ledger_qrun_1781290" q
ln -s "$base/runs/peak_ledger_run_1781289" lcdm
for b in q lcdm;do
    (cd "$b";sha256sum --strict --status -c calibrated.sha256)
done
git -C "$repo" show "$revision:provenance/tools/peak_dual_mask.py" > peak_dual_mask.py
cp q/registration.json .
for d in ic{8..14};do
    mkdir "$d"
    ln -s "../q/$d/ic_refmap" "$d/ic_pvar_00014"
    ln -s "../q/$d/ic_pvar_00013" "../q/$d/ic_deltab" "$d/"
done
sha256sum job.sbatch revision.txt registration.json peak_dual_mask.py q/calibrated.sha256 lcdm/{calibrated.sha256,summary.json} > inputs.sha256
sha256sum ic*/ic_* > candidates.sha256
py=/home/kjhan/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1
"$py" -IsB peak_dual_mask.py inputs > masks.json
"$py" -IsB - > summary.json <<'PY'
import json,numpy as np
from scipy.io import FortranFile
from pathlib import Path
report=json.loads(Path("masks.json").read_text())
l=json.loads(Path("lcdm/summary.json").read_text())
assert report["14"]["marked"]==30114000
with FortranFile("lcdm/ic14/ic_pvar_00013") as mask, FortranFile("lcdm/ic14/ic_deltab") as rho:
    head=mask.read_record(np.uint8)
    np.testing.assert_array_equal(head,rho.read_record(np.uint8))
    nx,ny,nz=head[:12].view("<i4")
    om,ol,h,ob=head[32:].view("<f4").astype(float)
    np.testing.assert_allclose([om,ol,h,ob],[.315,.685,67.36,.0493017],rtol=1e-6)
    mass=0.
    for k in range(nz):
        tag=mask.read_reals("<f4")
        d=rho.read_reals("<f4").astype(float)
        assert len(d)==nx*ny and np.all(d>-1) and np.isfinite(d).all()
        mass+=np.sum(tag*(1+d))/8**14
np.testing.assert_allclose(mass*ob/om,l["tag_mass"],rtol=1e-6,atol=0.)
print(json.dumps(dict(levels=len(report),common_cells=report["14"]["marked"],
    volume_fraction=report["14"]["marked"]/8**14,q_tag_over_cosmic_gas=report["14"]["mass"],
    lcdm_tag_over_cosmic_gas=mass,lcdm_measured_tag=l["tag_mass"],
    lcdm_predicted_tag=mass*ob/om),indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256 candidates.sha256
sha256sum inputs.sha256 candidates.sha256 job.sbatch revision.txt registration.json masks.json summary.json > artifacts.sha256
echo REFERENCE_MASK_VERIFIED > COMPLETE
