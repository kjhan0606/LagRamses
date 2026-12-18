"""Periodic QUMOND response to imposed, uniform external Newtonian fields."""
from contextlib import ExitStack
import json
from pathlib import Path
import struct
import sys

import numpy as np
from scipy.fft import rfftn, irfftn, set_workers

from lcdm_g434_music_replay import open_field, read_plane

N = 256
H = .6736
L = 25/H
OMEGA = .0493017
A = .01
A0 = 1.2e-10
MPC = 3.085677581491367e22
# Physical peculiar g_N/a0 for inverse comoving wavenumber measured in Mpc.
C = 1.5*OMEGA*(100000*H)**2/(A*A*MPC*A0)
TARGET = np.array([127,128,128])


def wave(n):
    f = 2*np.pi*np.fft.fftfreq(n,d=L/n)
    k = (f[:,None,None],f[None,:,None],f[None,None,:n//2+1])
    k2 = sum(v**2 for v in k)
    k2[0,0,0] = np.inf
    k2[n//2,:,:] = k2[:,n//2,:] = k2[:,:,n//2] = np.inf
    return k,k2


def read(path):
    with ExitStack() as stack:
        stream, raw, shape = open_field(stack,path)
        assert shape == (N,)*3
        np.testing.assert_allclose(struct.unpack("<3i9f",raw)[3:],
                                   [L/N,0,0,0,A,OMEGA,1-OMEGA,H*100,OMEGA],rtol=2e-6)
        return np.stack([read_plane(stream,N*N,path) for _ in range(N)]).reshape(shape).T.astype(float)


def solve(g,ext,k,k2):
    # Project nu(g_N+g_e)*(g_N+g_e) onto non-zero longitudinal modes.
    mag = np.sqrt(sum((v+e)**2 for v,e in zip(g,ext)))
    nu = .5+np.sqrt(.25+np.divide(1.,mag,out=np.zeros_like(mag),where=mag>0))
    dot = sum(q*rfftn((v+e)*nu) for q,v,e in zip(k,g,ext))/k2
    return [irfftn(q*dot) for q in k]


def measure(field,step):
    # Subtract the two vector accelerations across a diameter of 8 fine cells.
    radial = []
    for i,v in enumerate(field):
        d = np.eye(3,dtype=int)[i]*(4//step)
        t = TARGET//step
        radial.append(float((v[tuple(t-d)]-v[tuple(t+d)])/2))
    return dict(inward=radial,mean_inward=float(np.mean(radial)),
                rms=float(np.sqrt(sum(np.mean(v*v) for v in field))))


def main(path):
    k,k2 = wave(N)
    delta = rfftn(read(path))
    # Keep the same smooth input on both lattices. Repeat with the untruncated input.
    results = {}
    for cutoff in (48,None):
        src = 1j*C*delta/k2
        if cutoff:
            src[k2>(cutoff*2*np.pi/L)**2] = 0
        gravity = [irfftn(q*src) for q in k]
        for step in ((2,1) if cutoff else (1,)):
            # Select coarse grid points including the original target.
            slices = tuple(slice(int(t%step),None,step) for t in TARGET)
            g = [v[slices] for v in gravity]
            q,q2 = wave(N//step)
            newton = measure(g,step)
            assert newton["mean_inward"] > 0
            # The longitudinal projection must reproduce a Newtonian gradient.
            dot = sum(u*rfftn(v) for u,v in zip(q,g))/q2
            for u,v in zip(q,g):
                np.testing.assert_allclose(irfftn(u*dot),v,rtol=0,atol=1.e-11*newton["rms"])
            del dot
            zero = measure(solve(g,np.zeros(3),q,q2),step)
            assert zero["mean_inward"] > 0
            cases = []
            for factor in (1,10,100):
                for direction in (np.eye(3)[0], -np.eye(3)[0], np.eye(3)[1], np.eye(3)[2]):
                    ext = factor*newton["rms"]*direction
                    entry = measure(solve(g,ext,q,q2),step)
                    ratio = entry["mean_inward"]/zero["mean_inward"]
                    cases.append(dict(factor=factor,external=ext.tolist(),ratio=ratio,**entry))
            key = f"n{N//step}_cut{cutoff}"
            results[key] = dict(newton=newton,zero_external=zero,cases=cases)
            print(key,newton,zero, [round(r["ratio"],6) for r in cases],file=sys.stderr,flush=True)
    return results


if __name__=="__main__":
    with set_workers(4):
        print(json.dumps(main(Path(sys.argv[1])),indent=2,allow_nan=False))
