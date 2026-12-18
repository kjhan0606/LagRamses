"""Separate the six fundamental modes from the z99 baryon density variance."""
from contextlib import ExitStack
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn
from scipy.signal import fftconvolve

from lcdm_g434_music_replay import open_field, read_plane
from qumond_parent_spectra import spline


def expectation(tables, length):
    n = int(256*length/25)
    freq = np.rint(np.fft.fftfreq(n)*n).astype(int)
    counts = np.bincount(freq**2).astype(float)
    multiplicity = np.rint(fftconvolve(fftconvolve(counts, counts), counts))
    assert multiplicity.min() == 0 and multiplicity.sum() == n**3 and multiplicity[1] == 6
    index = np.flatnonzero(multiplicity)[1:]
    k = np.sqrt(index)*2*np.pi/length
    weight = multiplicity[index]*k**.965*np.exp(-(k*25/256)**2)/length**3
    q, l = [spline(t, 2, k) for t in tables]
    def measure(t):
        power = weight*t**2
        return dict(fundamental=power[0]/power.sum(), variance_common_units=power.sum(),
                    below_original_box=power[index < (length/25)**2].sum()/power.sum())
    return dict(qumond=measure(q), lcdm=measure(l), cross=(weight*q*l).sum()/
                np.sqrt((weight*q*q).sum()*(weight*l*l).sum()), fundamental_transfer=[q[0],l[0]])


def modes(root):
    path = root/"zoom/ics/level_008/ic_deltab"
    with ExitStack() as stack:
        stream, _, shape = open_field(stack, path)
        assert shape == (256,)*3
        field = np.stack([read_plane(stream,256**2,path) for _ in range(256)]).reshape(shape).astype(float)
    return rfftn(field)/field.size, field.var()


def realized(q, l):
    freq = np.rint(np.fft.fftfreq(256)*256).astype(int)
    r2 = freq[:,None,None]**2+freq[None,:,None]**2+np.arange(129)[None,None,:]**2
    w = np.ones(129)*2
    w[[0,-1]] = 1
    weights = (r2>0)*w
    a, va = modes(q)
    b, vb = modes(l)
    def shell(x, y):
        return np.bincount(r2.ravel(), ((x*y.conj()).real*weights).ravel())
    aa, bb, ab = shell(a,a), shell(b,b), shell(a,b)
    np.testing.assert_allclose([aa.sum(), bb.sum()], [va,vb], rtol=1e-10,atol=0)
    out = {}
    for sigma in (0,1,2,4):
        f = np.exp(-np.arange(len(aa))*(sigma*2*np.pi/256)**2)
        x,y,z = aa*f, bb*f, ab*f
        out[sigma] = dict(qumond_fundamental=x[1]/x.sum(),lcdm_fundamental=y[1]/y.sum(),
                          cross=z.sum()/np.sqrt(x.sum()*y.sum()),fundamental_cross=z[1]/np.sqrt(x[1]*y[1]),
                          qumond_rms=np.sqrt(x.sum()),lcdm_rms=np.sqrt(y.sum()))
    return out


if __name__ == "__main__":
    roots = list(map(Path,sys.argv[1:]))
    data = [np.loadtxt(root/"transfer_z99.dat") for root in roots]
    print(json.dumps(dict(realized=realized(*roots),
                          expected={n:expectation(data,n) for n in (25,50,100,200)}),indent=2,allow_nan=False))
