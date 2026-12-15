"""Change only the refinement threshold in the L11 series and compare at fixed expansion."""
import json
from pathlib import Path
import re
import sys
import numpy as np
from g480_evolve import prepare, check, configuration
from g480_series import analyze, ROOT
from g480_match import samples, compare, interpolate, lattice, write


def settings():
    original = configuration()
    assert original.count('m_refine=100*8.')==1
    assert original==(ROOT/'g480_evolve_1758757/effective.nml').read_text()
    return original.replace('m_refine=100*8.','m_refine=100*4.')


def validate(prior):
    check(expected=settings())
    log = Path('run.log').read_text()
    limits = re.findall(r'\[RAR_AMR_MAP\] source=density [^\n]*?m_refine=\s*([\d.E+-]+)',log)
    assert limits and all(float(x)==4 for x in limits)
    analyze(prior,threshold=4)


def paired(low,control):
    assert (low/'effective.nml').read_text()==configuration()
    assert (control/'effective.nml').read_text()==settings()
    with np.load(ROOT/'g480_members_1758840/labels.npz') as z:
        pos = lattice(z['xyz'])
        v,i = z['virial_votes'],z['inner_votes']
    regions = dict(virial_all=v==5,virial_any=v>0,inner_any=i>0,full=v>=0)
    t,x = samples(low,11)
    s,y = samples(control,11)
    np.testing.assert_allclose(x[0],y[0],rtol=1e-12,atol=1e-18)
    records = []
    for k,a in enumerate(t):
        if not s[0]<=a<=s[-1]:
            continue
        z,i,j,w = interpolate(s,y,a)
        records.extend(compare(x[k],z,pos,regions,step=k,a=a,left=s[i],right=s[j],weight=w))
    assert max(r['step'] for r in records)>=10
    write(Path('threshold.csv'),records)
    logs = [json.loads((p/'evolution.json').read_text()) for p in (low,control)]
    assert logs[0]['particle_signature']==logs[1]['particle_signature']
    rows = []
    for k in range(1,13):
        for threshold,log in zip((8,4),logs):
            h = log['history'][str(k)]
            rows.append(dict(step=k,threshold=threshold,a=h['a'],grids=log['grid_counts']['11'][k],
                             finest_fraction=h['finest_on_finest'],coarse_on_finest=h['coarse_on_finest']))
    assert any(a['grids']!=b['grids'] for a,b in zip(rows[::2],rows[1::2]))
    write(Path('occupancy.csv'),rows)


if __name__=='__main__':
    mode,*rest = sys.argv[1:]
    if mode=='prepare':
        Path('effective.nml').write_text(settings())
        prepare(Path(rest[0]),True,12,threshold=4)
        assert Path('target.xyz').read_bytes()==(ROOT/'g480_reader_1758575/target.xyz').read_bytes()
    elif mode=='validate':
        validate(Path(rest[0]))
    else:
        assert mode=='compare'
        paired(*map(Path,rest))
