#!/bin/bash
#SBATCH --job-name=rar-dwarf-route-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_route_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_route_audit_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_dwarf_route_audit.sbatch")
src=$base/runs/dwarf_route_gate_1774122
file=$src/output_00003/data_00003.h5
out=$base/analysis/dwarf_route_audit_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
cp "$src/checkpoint.json" .
(cd "$src";sha256sum --status --strict -c inputs.sha256)
grep '^RAR_DMO_ROUTING ' "$src/run.log" > routing.txt
sha256sum routing.txt revision.txt job.sbatch checkpoint.json "$file" "$src/inputs.sha256" > inputs.sha256
env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -B - "$file" <<'PY' > totals.json
import sys,json,h5py,numpy as np
from pathlib import Path
N=512**3
meta=json.loads(Path('checkpoint.json').read_text())
assert meta['particles']==N and meta['coarse_step']==1374
levels={}
with h5py.File(sys.argv[1]) as f:
    p=f['particles']
    for offset in range(0,N,2**20):
        sl=slice(offset,offset+2**20)
        level=p['levelp'][sl]
        idx=p['identity'][sl]
        mass=p['mass'][sl]
        vv=sum(p['v_'+str(d)][sl]**2 for d in (1,2,3))
        assert np.all(mass==1/N) and np.isfinite(vv).all()
        for l in np.unique(level):
            m=level==l
            line=levels.setdefault(int(l),[0,0,0.,0.])
            line[0]+=int(m.sum())
            line[1]+=int(idx[m].sum(dtype=np.int64))
            line[2]+=float(mass[m].sum())
            line[3]+=float(.5*np.dot(vv[m],mass[m]))
totals=[sum(row[k] for row in levels.values()) for k in range(4)]
assert totals[:3]==[N,N*(N+1)//2,1.]
rows=[s.split() for s in Path("routing.txt").read_text().splitlines()]
assert [s[1] for s in rows]==["0","1"]
for r in rows:
    assert list(map(int,r[2:4]))==totals[:2]
    np.testing.assert_allclose(list(map(float,r[4:])),totals[2:],rtol=1e-10,atol=0)
print(json.dumps(dict(columns=["count","id_sum","mass","kinetic"],levels=levels,total=totals),indent=2))
PY
sha256sum --status --strict -c inputs.sha256
sha256sum routing.txt revision.txt job.sbatch checkpoint.json inputs.sha256 totals.json > artifacts.sha256
echo DMO_ROUTE_INVENTORY_VERIFIED > COMPLETE
