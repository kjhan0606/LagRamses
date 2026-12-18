#!/bin/bash
set -euo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
d=$base/analysis/check_l13_mask_$SLURM_JOB_ID
mkdir "$d"
cp "$0" "$d/job.sbatch"
for name in qumond_peak_checkpoint lcdm_g205_spatial_refinement_z49 lcdm_g434_music_replay; do git show "$REV:provenance/tools/$name.py" > "$d/$name.py"; done
cd "$d"
echo "$REV" > revision.txt
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python3 -B - <<'PY'
from qumond_peak_checkpoint import *
base=Path('/gpfs/kjhan/RAR_QUMOND/runs')
g=base/'qumond_peak_l13_gate_1772596'
keys=marked_oct_keys(g/'ic13/ic_refmap',json.loads((g/'registration.json').read_text()))
print("L13 marked octs",keys.size,flush=True)
assert coverage(keys,keys)["missing_cells"]==0
offset=np.r_[keys[1:], 4096**3-1]
assert coverage(keys,offset)==dict(marked_cells=30114000,missing_cells=8,extra_cells=8)
print("Same-size displaced oct detected",flush=True)
p=base/'qumond_g434_sources_1765622'
summary=json.loads((p/'summary.json').read_text())
with h5py.File(p/'output_00003/data_00003.h5') as f:
    try: check_mesh(f,summary,12)
    except AssertionError: print('Rejected earlier checkpoint',flush=True)
    else: raise ValueError("Old epoch accepted")
file,=[line.split()[1] for line in (p/'checkpoint.sha256').read_text().splitlines() if line.endswith('.h5')]
with h5py.File(p/file) as f:
    print(file,"step",f["header"].attrs["nstep_coarse"].item(),flush=True)
    print("Reference octs on top",check_mesh(f,summary,12).size)
PY
