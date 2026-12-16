"""Group 480 L12 reader and bound on gas mass changes under restriction."""
import json
from pathlib import Path
import re
import sys
import numpy as np
from g480_hread import deck,check
from lcdm_g434_trace_density import grid

archive = Path('provenance/results')
reference = archive/'g480_read12_1758889'
fb = .0493017/.315


def config():
    text = deck(99).replace('levelmax=11','levelmax=12')
    text = text.replace("  initfile(4)='ic11'","  initfile(4)='ic11'\n  initfile(5)='ic12'")
    text = text.replace('ngridmax=5000000','ngridmax=8000000').replace('ngridtot=40000000','ngridtot=64000000')
    assert text.count('initfile(')==5
    for line in ("initfile(5)='ic12'",'levelmax=12','ngridmax=8000000','ngridtot=64000000',
                 'npartmax=32000000','nparttot=256000000','m_refine=100*-1.','nremap=10'):
        assert text.splitlines().count('  '+line)==1
    return text


def budget(ic,last):
    def read(i):
        return grid(ic/f'ics/level_{i:03d}/ic_deltab',99,i)
    parent,origin = read(8)
    assert not origin.any() and parent.shape==(256,)*3
    mean = float(parent.mean(dtype=float))
    terms = {}
    for i in range(9,last+1):
        child,o = read(i)
        assert not (o%2).any() and not (np.array(child.shape)%2).any()
        start = (o//2-origin)[::-1]
        shape = np.array(child.shape)//2
        assert (start>=0).all() and (start+shape<=parent.shape).all()
        box = tuple(slice(v,v+w) for v,w in zip(start,shape))
        avg = child.reshape(shape[0],2,shape[1],2,shape[2],2).mean(axis=(1,3,5),dtype=float)
        delta = avg-parent[box]
        assert np.isfinite(delta).all()
        terms[str(i)] = float(abs(delta).sum()/8**(i-1))
        parent,origin = child,o
    bound = abs(mean)+sum(terms.values())
    assert np.isfinite(bound)
    return dict(mean_contrast=mean,absolute_increments=terms,relative_bound=bound)


def audit(ic,run,last):
    assert (run/'effective.nml').read_text()==(deck(99) if last==11 else config())
    log = (run/'run.log').read_text()
    d,leaves = check(log,last,99)
    if last==11:
        old = json.loads((archive/'g480_hread_1762979/reader.json').read_text())
        expected = old['leaves']
        assert d['levels']==old['levels']
    else:
        expected = json.loads((reference/'reader.json').read_text())['initial_counts']
    assert {str(k):v for k,v in leaves.items()}==expected
    raw = json.loads((ic/'audit.json').read_text())
    assert raw['redshift']==99
    for r,a in zip(d['levels'],raw['levels'],strict=True):
        assert r['level']==a['level']
        relative = r['minimum']/(10*r['floor'])-1
        assert a['gas']['minimum']-2e-6<=relative<=a['gas']['maximum']+2e-6
        if r['level']==8:
            assert abs(relative-a['gas']['minimum'])<2e-6
        assert r['active_nonpositive']<=a['gas']['nonpositive']
    gas = budget(ic,last)
    gas['floor_fraction'] = sum(r['leaf_added_mass_code'] for r in d['levels'])/fb
    gas['relative_bound_with_floor'] = gas['relative_bound']+gas['floor_fraction']
    mass = [float(t) for t in re.findall(r'\bMtot=\s*(\S+)',log)]
    assert mass and all(abs(x-fb)<=.0005+fb*gas['relative_bound_with_floor'] for x in mass)
    mg = re.findall(r'Level=\s*(\d+)\s+Step=\s*(\d+)\s+Error=\s*(\S+)',log)
    assert set(int(i) for i,n,e in mg)==set(range(9,last+1))
    assert all(0<int(n)<=100 and 0<=float(e)<=1.001e-4 for i,n,e in mg)
    d.update(leaves=leaves,particles=sum(leaves.values()),gas=gas,logged_mass=mass,
             max_iterations=max(int(n) for i,n,e in mg),max_error=max(float(e) for i,n,e in mg))
    return d


if __name__=='__main__':
    if sys.argv[1]=='prepare':
        d = audit(Path(sys.argv[2]),Path(sys.argv[3]),11)
        assert d['gas']['floor_fraction']==0 and d['particles']==30465513
        Path('effective.nml').write_text(config())
        path = 'regression.json'
    else:
        assert sys.argv[1]=='verify'
        d = audit(Path(sys.argv[2]),Path('.'),12)
        path = 'reader.json'
    Path(path).write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
