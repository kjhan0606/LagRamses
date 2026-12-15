"""Recover a shared step-one energy reference from the paired diagnostics."""
from math import log, isclose
import h5py
import json
from pathlib import Path
import sys

with h5py.File(sys.argv[1],'r') as f:
    h = f['header'].attrs
    fields = 'nstep_coarse aexp aexp_old const epot_tot_int epot_tot_old mass_tot_0'
    header = {k:h[k].item() for k in fields.split()}
assert header['nstep_coarse']==1
def parse(name,steps):
    lines = Path(name).read_text().splitlines()
    assert any('Run completed' in s for s in lines)
    energy = [s.split() for s in lines if 'G480_ENERGY_REF' in s]
    clock = [s.split() for s in lines if s.startswith('G480_CENSUS ') and s.split()[2]=='8']
    main = [s.split() for s in lines if 'Main step=' in s]
    for table in (energy,clock,main):
        assert [int(r[2 if table is main else 1]) for r in table]==steps
    return [(float(c[3]),*map(float,e[2:]),float(m[m.index('econs=')+1]))
            for e,c,m in zip(energy,clock,main,strict=True)]

start,end = parse('continuous.log',[1,2])
restart, = parse('resumed.log',[2])
a1,c1,i1,p1,k1,_ = start
assert a1==header['aexp'] and end[0]==restart[0] and c1==i1==0
c = p1+k1
assert isclose(end[1],c,rel_tol=1e-14)
def compare(row):
    a,ref,integ,p,k,reported = row
    shared = (p+p1)*.5*log(a/a1)
    val = (k+p-shared-c)/(k-(p-shared-c))
    return dict(a=a,reference=ref,integral=integ,potential=p,kinetic=k,
                reported=reported,reconstructed_integral=shared,common_econs=val)
u,v = map(compare,(end,restart))
assert isclose(u['integral'],u['reconstructed_integral'],rel_tol=1e-12)
assert float(format(u['common_econs'],'.2e'))==u['reported']
assert v['reference']==v['integral']==v['reported']==0
report = dict(header=header,first=start,continuous=u,restarted=v,
              difference=v['common_econs']-u['common_econs'])
Path('energy.json').write_text(json.dumps(report,allow_nan=False,indent=2)+'\n')
