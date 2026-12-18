"""Measure IC differences on the shared finest mask, before either gravity update."""
from contextlib import ExitStack
import json
from pathlib import Path
import struct

import numpy as np
from scipy.io import FortranFile, FortranEOFError

fields = ['ic_deltab', 'ic_velbx', 'ic_velby', 'ic_velbz']
sums = np.zeros((9, 9))
pairs = np.zeros((9, 9))
previous = None

def moments(a):
    a = a.reshape(8, -1)
    x = np.vstack([np.ones(a.shape[1]), a])
    return x @ x.T

with ExitStack() as stack:
    streams = []
    for model, mask in [('l', 'ic_pvar_00013'), ('q', 'ic_refmap')]:
        for field in [mask] + fields:
            f = stack.enter_context(FortranFile(Path(model)/'ic14'/field))
            h = struct.unpack('<3i9f', f.read_record(np.uint8))
            if not streams:
                origin = h
            assert h[:8] == origin[:8] and h[10:] == origin[10:]
            np.testing.assert_allclose(h[7:], [.01, .315 if model=='l' else .0493017,
                                       .685 if model=='l' else .9506983, 67.36, .0493017], rtol=2e-6)
            streams.append(f)
    nx, ny, nz = origin[:3]
    for iz in range(nz):
        p = np.stack([f.read_reals('<f4').reshape(ny, nx) for f in streams])
        np.testing.assert_array_equal(p[0], p[5])
        assert np.all((p[0]==0)|(p[0]==1))
        m = p[0].astype(bool)
        a = p[[1,2,3,4,6,7,8,9]].astype(float)
        assert np.isfinite(a).all() and np.min(a[[0,4]]) > -1
        sums += moments(a[:,m])
        # Each interior face once. Exclude the edge of the GRAFIC cutout.
        for axis in (0,1):
            both = np.take(m,range(1,m.shape[axis]),axis) & np.take(m,range(m.shape[axis]-1),axis)
            pairs += moments(np.diff(a,axis=axis+1)[:,both])
        if previous is not None:
            x, valid = previous
            both = valid & m
            pairs += moments(a[:,both]-x[:,both])
        previous = a,m
    for f in streams:
        try:
            f.read_record(np.uint8)
        except FortranEOFError:
            continue
        raise ValueError('Trailing GRAFIC record')

def stats(g, center):
    c = g[1:,1:]/g[0,0]
    if center:
        mean = g[0,1:]/g[0,0]
        c -= np.outer(mean,mean)
    out = dict(count=int(g[0,0]))
    for label, ii in [('delta_b',[0]),('velocity_km_s',[1,2,3])]:
        i = np.array(ii)
        ll, qq, lq = c[i,i].sum(), c[i+4,i+4].sum(), c[i,i+4].sum()
        assert ll>0 and qq>0
        r = lq/np.sqrt(ll*qq)
        assert abs(r)<=1+1e-12
        scale = max(0.,lq/ll)
        out[label] = dict(l_rms=np.sqrt(ll),q_rms=np.sqrt(qq),cosine=r,
                          fit_q_from_l=scale, residual_over_q=np.sqrt(max(0.,1-scale*lq/qq)))
    return out

assert sums[0,0] == 30114000 and 0 < pairs[0,0] < 3*sums[0,0]
mean = sums[0,1:]/sums[0,0]
print(json.dumps(dict(grafic_header_l=origin,mean_l=mean[:4].tolist(),mean_q=mean[4:].tolist(),
    q_over_l_baryon_mass=(1+mean[4])/(1+mean[0]),centered_cells=stats(sums,True),
    face_differences=stats(pairs,False)),indent=2,allow_nan=False))
