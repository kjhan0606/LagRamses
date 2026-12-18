"""Controlled long-mode additions to a tiled baryonic perturbation at z=99."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn, set_workers

from peak_external_field import C, H, N, TARGET, read, solve, wave
from qumond_parent_spectra import spline

BOX = 100.
COPIES = 4
R = 4*25/N
ORIGIN = (0,0,0)


def inward(g,n):
    d = int(round(n*R/BOX))
    assert d*BOX/n == R
    return float(sum(v[tuple(-axis)]-v[tuple(axis)] for v,axis in zip(g,d*np.eye(3,dtype=int)))/6)


def short_modes(root):
    field = read(root/"zoom/ics/level_008/ic_deltab")
    field = np.roll(field,-TARGET,axis=(0,1,2))
    k,k2 = wave(N)
    source = 1j*C*rfftn(field)/k2
    source[k2>(28*2*np.pi*H/25)**2] = 0
    return [irfftn(v*source) for v in k]


def long_modes(n,seed,table,meta):
    # Unit Fourier variance, Hermitian pairs, identical low modes for every resolution.
    rng = np.random.default_rng([20261218,100,seed])
    w = rfftn(rng.standard_normal((16,)*3))/16**1.5
    f = np.rint(np.fft.fftfreq(16)*16).astype(int)
    x,y,z = np.broadcast_arrays(f[:,None,None],f[None,:,None],np.arange(9)[None,None,:])
    s = x*x+y*y+z*z
    keep = (s>0)&(s<COPIES**2)
    index = tuple(v[keep] for v in (x,y,z))
    k = 2*np.pi/BOX*np.sqrt(s[keep])
    amp = w[index]*np.sqrt(meta["force_pnorm"]*(2*np.pi/BOX)**3*k**meta["nspec"])*spline(table,2,k)
    result = []
    half = np.zeros((n,n,n//2+1),complex)
    for axis in index:
        values = 1j*C*amp*(axis*2*np.pi/BOX)/(H*k*k)
        half[index] = values*n**3
        g = irfftn(half)
        np.testing.assert_allclose(g[ORIGIN],np.sum(np.where(index[2]==0,1,2)*values.real),
                                   atol=1.e-13,rtol=0)
        result.append(g)
    return result


def run(n,short,table,meta,seeds):
    k,k2 = wave(n)
    # wave() uses 25 Mpc/h. The common length cancels in the projection.
    step = N*COPIES//n
    tiled = [np.tile(v[::step,::step,::step],(COPIES,)*3) for v in short]
    def q(g):
        return inward(solve(g,np.zeros(3),k,k2),n)
    baseline = q(tiled)
    newton = inward(tiled,n)
    np.testing.assert_allclose(newton,inward(short,N*COPIES),rtol=1.e-11)
    rows = []
    for seed in seeds:
        long = long_modes(n,seed,table,meta)
        qlong = q(long)
        for sign in (1,-1):
            total = [a+sign*b for a,b in zip(tiled,long)]
            net = q(total)
            linear = inward(total,n)
            np.testing.assert_allclose(linear,newton+sign*inward(long,n),atol=1.e-15,rtol=0)
            row = dict(seed=seed,sign=sign,long_at_target=[sign*v[ORIGIN] for v in long],
                       newton_total=linear,q_total=net,q_long=sign*qlong,
                       added_short_response=(net-sign*qlong)/baseline)
            rows.append(row)
            print(n,seed,sign,linear,net,sign*qlong,row["added_short_response"],file=sys.stderr,flush=True)
            del total
        del long
    return dict(n=n,newton_short=newton,q_short=baseline,rows=rows)


if __name__=="__main__":
    root = Path(sys.argv[1])
    table = np.loadtxt(root/"transfer_z99.dat")
    meta = json.loads((root/"normalization.json").read_text())
    with set_workers(4):
        short = short_modes(root)
        coarse = run(256,short,table,meta,range(8))
        fine = run(512,short,table,meta,range(2))
    print(json.dumps(dict(box=BOX,radius=R,coarse=coarse,fine=fine),indent=2,allow_nan=False))
