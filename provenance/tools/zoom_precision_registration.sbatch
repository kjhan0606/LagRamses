#!/bin/bash
#SBATCH --job-name=rar-phase-precision
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/phase_precision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/phase_precision_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_precision_registration.sbatch)
out=$base/analysis/zoom_precision_registration_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/lcdm_g434_enclosing.py >lcdm_g434_enclosing.py
show results/lcdm_g434_multifluid_l12_1594575/audit_trace_coverage.py >audit_trace_coverage.py
show results/qumond_gr_transfer_sampling_1272228/verify_parent_noise.py >verify_parent_noise.py
ref=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
trial=$base/analysis/zoom_ic_precision_1802438
(cd "$ref"; grep '  g434/wnoise_0008.bin$' reference_noise.sha256 | sha256sum --strict --status -c -)
(cd "$trial"; grep -Fxq TWO_PRECISION_ZOOM_FIELDS_MEASURED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
sha256sum "$ref"/g434/wnoise_0008.bin "$trial"/{single,double}/l/{wnoise_0008.bin,music.conf_log.txt} *.py >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u PYTHONPATH -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB - "$ref" "$trial" <<'PY'
import json
from pathlib import Path
import re
import sys

import numpy as np
from lcdm_g434_enclosing import compare_noise, open_base_noise

ref, trial = map(Path, sys.argv[1:])
anchor = ref / "g434/wnoise_0008.bin"
anchor_shift = np.array([-50,119,10])
results = {}
for precision in ("double", "single"):
    root = trial / precision / "l"
    shifts = re.findall(r"Domain shifted by\s*\(([^)]*)\)", (root/"music.conf_log.txt").read_text())
    assert len(shifts) == 2 and shifts[0] == shifts[1]
    shift = np.array([int(value) for value in shifts[0].split(",")])
    cache = root / "wnoise_0008.bin"
    aligned = compare_noise(cache, shift, anchor, anchor_shift, precision)
    displaced = compare_noise(cache, shift + [1,0,0], anchor, anchor_shift, precision)
    assert aligned["agrees_to_roundoff"] and not displaced["agrees_to_roundoff"]
    results[precision] = dict(shift=shift.tolist(), aligned=aligned, displaced_by_one_cell=displaced)
try:
    open_base_noise(trial/"single/l/wnoise_0008.bin", "double")
except ValueError:
    pass
else:
    raise ValueError("Single-precision data passed a double-precision request")
Path("registration.json").write_text(json.dumps(results, indent=2)+"\n")
PY
sha256sum --strict --status -c inputs.sha256
sha256sum registration.json inputs.sha256 revision.txt job.sbatch >artifacts.sha256
echo REGISTERED_PARENT_PHASES_VERIFIED >COMPLETE
