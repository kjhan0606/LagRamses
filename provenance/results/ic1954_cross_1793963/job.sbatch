#!/bin/bash
#SBATCH --job-name=rar-ic1954-cross
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=34G
#SBATCH --time=00:45:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_cross_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ic1954_cross_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
mode=crossed
options=(--extension --planes)
module purge
module load python/3.11
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ic1954_cross.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
out=$base/ic1954_cross_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf "%s\n" "$mode" > mode.txt
printf '%s\n' 'Static force solve. Zero snapshots and backups. Only intensity maps and photometry.' "free_bytes=$free" > output_policy.txt
data=$project/data/mhongoose
inputs=provenance/results/mhongoose_dr3_screen_inputs
register=provenance/results/ic1954_blind_inputs
parent=provenance/results/mhongoose_dr3_photometry_1765694
git -C "$repo" archive "$rev" provenance/tools "$inputs" "$register" "$parent" | tar -xf -
(cd "$parent"; grep -Fxq MHONGOOSE_DR3_PHOTOMETRY_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
(cd "$data/dr3_s4g"; sha256sum --strict --status -c "$out/$inputs/s4g.sha256")
(cd "$data/dr3_co"; sha256sum --strict --status -c "$out/$register/co.sha256")
sha256sum revision.txt mode.txt output_policy.txt job.sbatch "$inputs/"*.csv "$inputs/s4g.sha256" \
    "$register/co.sha256" "$parent/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
git -C "$repo" show "$rev:provenance/results/ic1954_shape_1793956/shape.json" >shape.json
/home/kjhan/miniconda3/bin/python -IsB - "$parent/light.json" <<'PY'
import json, sys
from pathlib import Path
parent, = json.loads(Path(sys.argv[1]).read_text())
hi, ir = [parent["geometries"][k+"_geometry"] for k in ("hi","infrared")]
shape = json.loads(Path("shape.json").read_text())["images"]["r05"]
assert shape["global_pa"] == hi["pa_deg"]
inner, = [m for m in shape["moments"] if m["inner"] == 0 and m["outer"] == 104]
parent["geometries"] = {
    "hi_ir": dict(pa_deg=hi["pa_deg"], q=ir["q"]),
    "ir_hi": dict(pa_deg=ir["pa_deg"], q=hi["q"]),
    "inner_hi": dict(pa_deg=inner["pa"], q=hi["q"]),
    "inner_ir": dict(pa_deg=inner["pa"], q=ir["q"])}
Path("cross.json").write_text(json.dumps([parent],allow_nan=False,indent=2)+"\n")
PY
sha256sum shape.json cross.json >>inputs.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/ic1954_blind.py \
    "$data" "$inputs" cross.json "$data/dr3_co/ic1954_12m+7m+tp_co21_broad_mom0.fits" predictions "${options[@]}"
/home/kjhan/miniconda3/bin/python -IsB - <<'PY'
from pathlib import Path
import numpy as np
maps = Path("predictions/maps")
assert len(list(maps.glob("*.npz"))) == 8
assert len(list(maps.glob("*.npy"))) == 16
for f in maps.glob("*.npy"):
    n = int(f.stem.split("_")[-1])
    a = np.load(f)
    assert a.shape == (2,2,n,n) and np.all(np.isfinite(a))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum predictions/maps/* >planes.sha256
sha256sum inputs.sha256 job.sbatch revision.txt output_policy.txt mode.txt cross.json shape.json planes.sha256 predictions/*.{json,csv} > artifacts.sha256
echo IC1954_CROSS_PLANES_VERIFIED > COMPLETE
