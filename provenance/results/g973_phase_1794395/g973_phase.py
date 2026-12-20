"""Register the MUSIC caches and compare two-fluid fields at fixed traced sites."""
import json
from pathlib import Path
import re
import sys

import numpy as np

sys.path.insert(0, str(Path.cwd()))
from lcdm_g434_trace_density import grid, traced
from lcdm_g434_displaced import targets, clearance, stencil_margin

base = Path('/gpfs/kjhan/RAR_QUMOND/initial_conditions')
old = base/'lcdm_g973_l12_1757119'
parent = base/'dmo_parent_z49_n512_1754998/work/wnoise_0009.bin'


def noise(path, n):
    assert path.stat().st_size == 12+8*n**3
    np.testing.assert_array_equal(np.fromfile(path, '<u4', 3), [n]*3)
    return np.memmap(path, mode='r', dtype='<f8', offset=12, shape=(n,)*3)


def stats(a, b):
    a, b = a.astype(float).ravel(), b.astype(float).ravel()
    assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    d = a-b
    return dict(n=len(a), relative_rms=np.linalg.norm(d)/np.linalg.norm(b),
                correlation=np.corrcoef(a,b)[0,1], max_abs=np.max(np.abs(d)))


def phase(new, cells, shift):
    ref = noise(parent,512)
    octets = np.indices((2,2,2)).reshape(3,-1).T
    xyz = (2*cells[:,None,:]+octets).reshape(-1,3)
    samples = ref[tuple(xyz.T)]
    control = ref[tuple(((xyz+[1,0,0])%512).T)]
    txt = (old/'g973/music.conf_log.txt').read_text().split('Grid structure for density convolution:')[1]
    pos, size = re.search(r'Level\s+9 :\s+offset = \(([^)]+)\).*?size = \(([^)]+)\)',txt,re.S).groups()
    side = 2*np.fromstring(size,sep=',',dtype=int)
    assert (side==side[0]).all()
    index = (xyz+2*shift-2*np.fromstring(pos,sep=',',dtype=int)+side//4)%512
    assert (index<side).all()
    original = noise(old/'g973/wnoise_0009.bin',int(side[0]))[tuple(index.T)]
    prior = stats(original,samples)
    saved = json.loads((old/'gas_and_phase.json').read_text())['noise9']
    for key in ('relative_rms','correlation'):
        np.testing.assert_allclose(prior[key],saved[key],atol=1e-12,rtol=0)
    np.testing.assert_allclose(stats(original,control)['correlation'],saved['displaced_x'],atol=1e-12)
    actual = noise(new/'g973/wnoise_0009.bin',512)
    # MUSIC noise is ordered xyz. The GRAFIC reader below uses zyx.
    trial = actual[tuple(((xyz+2*shift)%512).T)]
    delta2, norm2, worst, changed = 0., 0., 0., 0
    for first in range(0,512,8):
        block = ref[first:first+8]
        right = actual[(np.arange(first,first+8)+2*shift[0])%512]
        diff = np.roll(right,-2*shift[1:],axis=(1,2))-block
        assert np.isfinite(diff).all()
        delta2 += float(np.sum(diff**2))
        norm2 += float(np.sum(block**2))
        worst = max(worst,float(np.abs(diff).max()))
        changed += int(np.count_nonzero(diff))
    report = dict(original=prior,trial=stats(trial,samples),x_shift=stats(trial,control),
                  periodic=dict(n=512**3, unequal=changed, relative_rms=(delta2/norm2)**.5,
                                max_abs=worst), shift_512=(2*shift).tolist())
    Path('phase.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    assert worst<1.e-12 and abs(report['x_shift']['correlation'])<.1


def fields(new, cells, shift):
    levels = []
    blocks = (cells+shift)%256
    for lev in range(8,13):
        folder = Path('ics')/f'level_{lev:03d}'
        mask, offset = grid(new/folder/'ic_refmap',99,lev)
        for path in (old/folder/'ic_refmap', new/folder/'ic_pvar_00001'):
            data, origin = grid(path,99,lev)
            np.testing.assert_array_equal(origin,offset)
            assert np.array_equal(data,mask)
        assert np.all((mask==0)|(mask==1))
        row = dict(level=lev, marked=int(mask.sum(dtype=np.float64)),shape=list(mask.shape[::-1]))
        for name in ['deltab']+[p+a for p in ('posc','velc','velb') for a in 'xyz']:
            data, origin = grid(new/folder/('ic_'+name),99,lev)
            np.testing.assert_array_equal(origin,offset)
            assert data.shape == mask.shape and np.isfinite(data).all()
            if name=='deltab':
                row['min_density_ratio'] = 1.+float(data.min())
                assert row['min_density_ratio']>.1
        levels.append(row)
    distance = clearance(mask)
    output = {}
    delta = []
    for name in ['deltab']+[p+a for p in ('posc','velc','velb') for a in 'xyz']:
        pair = []
        for root in [new,old]:
            data, origin = grid(root/folder/('ic_'+name),99,12)
            np.testing.assert_array_equal(origin,offset)
            assert data.shape==mask.shape
            pair.append(traced(mask,data,offset,blocks,16))
        output[name] = stats(*pair)
        if name.startswith('posc'):
            delta.append(pair[0])
    # traced() flattens z,y,x within each L8 cell, x fastest.
    child = np.indices((16,)*3).reshape(3,-1).T[:,::-1]
    margins = []
    with (new/'ics/level_008/ic_deltab').open('rb') as f:
        header = np.frombuffer(f.read(56),dtype='<f4')
    box = 256*float(header[4])*float(header[11])/100.
    np.testing.assert_allclose(box,25.,rtol=1.e-6)
    for start in range(0,len(blocks),16):
        xyz = blocks[start:start+16,None,:]*16+child
        raw = np.stack([d[start:start+16] for d in delta],axis=-1)
        _, disp = targets(xyz,raw,box,4096)
        margins.append(stencil_margin(distance,offset,xyz,disp,4096))
    margin = np.vstack(margins)
    assert margin.shape == (989,4096)
    report = dict(levels=levels, trace=output, children=margin.size,
                  incomplete=int((margin<0).sum()), below_four=int((margin<4).sum()),
                  minimum_layers=int(margin.min()), scope='IC coverage and response only, no evolved particle count.')
    Path('fields.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    assert report['incomplete']==0
    if new==old:
        assert report['below_four']==8 and report['minimum_layers']==3
        assert all(item['max_abs']==0 for item in output.values())


if __name__=='__main__':
    mode, new = sys.argv[1], Path(sys.argv[2])
    cells = np.floor(np.loadtxt(old/'points.txt')*256).astype(int)
    assert cells.shape==(989,3) and len(np.unique(cells,axis=0))==len(cells)
    shift = np.array(json.loads((old/'audit.json').read_text())['shift_xyz'])
    assert shift.tolist()==[-56,91,34]
    if mode in ('phase','fields'):
        phase(new,cells,shift)
    if mode in ('fields','replay'):
        fields(new,cells,shift)
