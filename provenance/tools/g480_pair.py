"""Compare shared random modes and child-averaged total-matter fields for Group 480."""
import json
from pathlib import Path
import re
import sys

import numpy as np
from lcdm_g434_trace_density import grid, traced
from rar_dwarf_parent_ic import FIELDS


def metrics(a, b):
    x, y = np.asarray(a, dtype=float).ravel(), np.asarray(b, dtype=float).ravel()
    assert x.shape == y.shape and np.isfinite(x).all() and np.isfinite(y).all()
    power = np.dot(x,x)
    assert power>0 and min(x.std(),y.std())>0
    return dict(samples=x.size, correlation=float(np.corrcoef(x,y)[0,1]),
                gain=float(np.dot(x,y)/power), relative_rms=float(np.linalg.norm(y-x)/np.sqrt(power)),
                mean_change=float((y-x).mean()))


def geometry(root):
    txt = (root/'work/music.conf_log.txt').read_text().split('Grid structure for density convolution:',1)[1]
    shift = np.fromstring(re.search(r'Domain shifted by\s*\(([^)]+)\)',txt)[1],sep=',',dtype=int)
    cfg = json.loads((root/'forecast.json').read_text())
    np.testing.assert_array_equal(shift,cfg['shift'])
    levels = {}
    absolute = np.zeros(3,dtype=int)
    for layer in cfg['levels']:
        i = layer['level']
        match = re.search(rf'Level\s+{i} :\s+offset = \(([^)]+)\).*?size = \(([^)]+)\)',txt,re.S)
        offset,size = (np.fromstring(v,sep=',',dtype=int) for v in match.groups())
        absolute = 2*(absolute+offset)
        side = layer['noise_side']
        np.testing.assert_array_equal(size*(1 if i==8 else 2),[side]*3)
        levels[i] = (absolute-shift*2**(i-8)-(side//4 if i>8 else 0),side)
    return shift,levels


def sample(root, levels, cells, i, dx=0):
    origin,side = levels[i]
    path = root/f'work/wnoise_{i:04d}.bin'
    np.testing.assert_array_equal(np.fromfile(path,dtype='<u4',count=3),[side]*3)
    assert path.stat().st_size == 12+8*side**3
    data = np.memmap(path,mode='r',offset=12,dtype='<f8',shape=(side,)*3)
    w = 2**(i-8)
    xyz = (cells*w-origin+[dx,0,0])%2**i
    assert (xyz+w<=side).all()
    values = np.empty((len(cells),w,w,w))
    for block, start in zip(values,xyz,strict=True):
        block[:] = data[tuple(slice(j,j+w) for j in start)]
    return values


def field(root, shift, cells, i, name):
    folder = root/f'ics/level_{i:03d}'
    data,origin = grid(folder/name,49,i)
    mask,other = grid(folder/'ic_refmap',49,i)
    np.testing.assert_array_equal(origin,other)
    w = 2**(i-8)
    values = traced(mask,data,origin,(cells+shift)%256,width=w)
    return values.reshape(len(cells),w,w,w)


def main(low,high,output):
    a,b = geometry(low),geometry(high)
    assert max(a[1])==11 and max(b[1])==12
    points = np.loadtxt(low/'points.txt')
    np.testing.assert_array_equal(points,np.loadtxt(high/'points.txt'))
    cells = np.floor(256*points).astype(int)
    assert len(cells)==len(np.unique(cells,axis=0))==2930
    result = dict(noise={},fields={},base_cells=len(cells))
    for i in range(8,12):
        x = sample(low,a[1],cells,i)
        y = sample(high,b[1],cells,i)
        row = metrics(x,y)
        row['offset_x_correlation'] = metrics(x,sample(high,b[1],cells,i,1))['correlation']
        result['noise'][i] = row
    for name in FIELDS:
        x = field(low,a[0],cells,11,name)
        y = field(high,b[0],cells,12,name).reshape(len(cells),8,2,8,2,8,2).mean(axis=(2,4,6))
        result['fields'][name] = dict(raw=metrics(x,y),
            within_parent=metrics(x-x.mean(axis=(1,2,3),keepdims=True),
                                  y-y.mean(axis=(1,2,3),keepdims=True)))
    result['registered'] = all(row['correlation']>.95 and abs(row['offset_x_correlation'])<.1
                               for row in result['noise'].values())
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    if not result['registered']:
        raise ValueError('Check registration before interpreting resolution effects')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
