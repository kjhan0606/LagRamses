"""Group 480 L11/L12 two-fluid IC preparation and paired diagnostics only."""
from configparser import ConfigParser
from pathlib import Path
import json
import sys
import numpy as np
from lcdm_g434_trace_density import grid,traced
from g480_displaced import run as displaced

REF = Path('provenance/results/g480_ic_1758457')
DEEP = Path('provenance/results/g480_l12_1758504')


def prepare(z=49,last=11):
    assert last==11 or (last==12 and z==99)
    ref = REF if last==11 else DEEP
    conf = ConfigParser(interpolation=None)
    conf.optionxform = str
    conf.read(ref/'work/music.conf')
    s = conf['setup']
    assert [s[k] for k in ('levelmin','levelmax','zstart','baryons','use_2LPT','use_LLA')]==[
        '8',str(last),'49','no','no','no']
    assert conf['output']['filename']=='../ics'
    assert conf['cosmology']['transfer']=='camb_file'
    s['baryons'] = 'yes'
    assert z in (49,99)
    s['zstart'] = str(z)
    if last==12:
        conf['random']['restart'] = 'yes'
    conf['cosmology']['transfer_file'] = f'../transfer_z{z}.dat'
    t = np.loadtxt(f'transfer_z{z}.dat')
    assert t.shape[1]==13 and np.isfinite(t).all() and np.all(np.diff(t[:,0])>0)
    assert t[0,0]<2*np.pi/25 and t[-1,0]>np.sqrt(3)*np.pi*2**last/25
    assert not np.array_equal(t[:,1],t[:,2]) and not np.array_equal(t[:,10],t[:,11])
    levels = json.loads((ref/'forecast.json').read_text())['levels']
    assert [l['level'] for l in levels]==list(range(8,last+1))
    size = sum(12+8*l['noise_side']**3+12*(56+8*l['size'][2]+4*int(np.prod(l['size']))) for l in levels)
    assert size<(20 if last==11 else 80)*2**30
    print('noise and 12 fields, estimated bytes',size)
    with open('work/music.conf','x') as f:
        conf.write(f)


def rms(x):
    return float(np.sqrt(np.mean(x*x,dtype=float)))


def density(d):
    return dict(count=d.size,minimum=float(d.min()),maximum=float(d.max()),rms=rms(d),
                nonpositive=int((d<=-1).sum()))


def verify(parent,mapping,z=49,last=11):
    assert last==11 or (last==12 and z==99)
    ref = REF if last==11 else DEEP
    forecast = json.loads((ref/'forecast.json').read_text())
    cells = (np.floor(np.loadtxt('points.txt')*256).astype(int)+forecast['shift'])%256
    assert z in (49,99)
    report = dict(shift_xyz=forecast['shift'],base=8,redshift=z,points=len(cells),levels=[])
    fb = .0493017/.315
    for l in forecast['levels']:
        i = l['level']
        folder = Path(f'ics/level_{i:03d}')
        def field(name,old=False):
            a,origin = grid((parent if old else Path('.'))/folder/name,49 if old else z,i)
            np.testing.assert_array_equal(origin,l['origin'])
            assert list(a.shape[::-1])==l['size'] and np.isfinite(a).all()
            return a
        mask = field('ic_refmap')
        np.testing.assert_array_equal(mask,field('ic_refmap',True))
        np.testing.assert_array_equal(mask,field('ic_pvar_00001'))
        d = field('ic_deltab')
        row = dict(level=i,gas=density(d),marked=density(d[mask==1]),velocity={})
        if i==last:
            w = 2**(i-8)
            row['trace'] = density(traced(mask,d,np.array(l['origin']),cells,width=w))
            assert row['trace']['count']==2930*w**3
        for axis in 'xyz':
            pos = field('ic_posc'+axis)
            b,c = field('ic_velb'+axis),field('ic_velc'+axis)
            gap = rms(b-c)
            assert min(gap,rms(pos),rms(c),rms(b))>0
            stats = dict(relative_rms=gap,gas_rms=rms(b),cdm_rms=rms(c))
            if z==49:
                total = field('ic_velc'+axis,True)
                assert rms(total)>0
                stats['weighted_relative_gap'] = rms((1-fb)*c+fb*b-total)/rms(total)
            row['velocity'][axis] = stats
        report['levels'].append(row)
    Path('audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    displaced(Path('.'),mapping)
    ok = all(not row['gas']['nonpositive'] for row in report['levels'])
    Path('density_status.txt').write_text(('POSITIVE' if ok else 'NONPOSITIVE')+'\n')


if __name__=='__main__':
    if sys.argv[1]=='prepare12':
        prepare(99,12)
    elif sys.argv[1]=='verify12':
        verify(*map(Path,sys.argv[2:]),z=99,last=12)
    elif sys.argv[1] in ('prepare','prepare99'):
        prepare(99 if sys.argv[1]=='prepare99' else 49)
    else:
        assert sys.argv[1] in ('verify','verify99')
        verify(*map(Path,sys.argv[2:]),z=99 if sys.argv[1]=='verify99' else 49)
