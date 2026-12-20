#!/bin/bash
#SBATCH --job-name=rar-g434-q276
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_q276_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_q276_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/runs/qumond_g434_sources_1765640
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g434_q276.sbatch)
d=$base/analysis/g434_q276_${SLURM_JOB_ID:?}
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo 'Read-only output 00006 consistency and thermal check. No dumps or backups. Allow 1 GiB.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show g434_verified_epoch.py >g434_verified_epoch.py
python=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB)
"${python[@]}" - "$root/output_00006" >summary.json <<'PY'
from pathlib import Path
import json, math, sys
import h5py
sys.path.insert(0, str(Path.cwd()))
from g434_verified_epoch import endpoint

d = Path(sys.argv[1])
p = d / 'data_00006.h5'
def identity():
    st = p.stat()
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns
before = identity()
assert (d/'COMPLETE').read_text().strip() == '00006'
info = dict(line.replace(' ', '').split('=', 1) for line in
            (d/'info_00006.txt').read_text().splitlines() if '=' in line)
with h5py.File(p, 'r') as f:
    attrs = f['header'].attrs
    keys = ['aexp', 'time', 'nstep_coarse', 'ncpu', 'qumond_previous_step',
            'qumond_source_generation', 'qumond_sync_schema']
    h = {k: attrs[k].item() for k in keys}
    assert h['ncpu'] == int(info['ncpu']) == 16
    assert h['nstep_coarse'] == int(info['nstep_coarse']) == h['qumond_source_generation'] == 276
    assert h['qumond_previous_step'] == 275 and h['qumond_sync_schema'] == 2
    assert .015019007540725183 < h['aexp'] < .020
    for k in ['aexp', 'time']:
        assert math.isclose(h[k], float(info[k]), rel_tol=1e-13)
state = endpoint(p)
assert before == identity() and state['aexp'] == h['aexp']
print(json.dumps(dict(file=str(p), size=before[2], header=h, gas=state,
                      scope='Saved state only. No restart or intermediate thermal certification.'),
                 indent=2, allow_nan=False))
assert state['nonpositive'] == 0 and state['min_energy_density_code'] > 0
PY
sha256sum "$root"/output_00006/{COMPLETE,info_00006.txt,data_00006.h5} >checkpoint.sha256
sha256sum job.sbatch revision.txt policy.txt g434_verified_epoch.py summary.json checkpoint.sha256 >artifacts.sha256
echo G434_Q276_SAVED_STATE_VERIFIED >COMPLETE
