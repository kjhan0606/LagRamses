"""Full-band signed z=99 GR seeds, selected on short baryonic modes only."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn, set_workers
from scipy.ndimage import maximum_filter

from peak_external_field import C, H, OMEGA, solve
from qumond_parent_spectra import spline

N = 256
BOX = 100.
R = BOX/N
F = 2*np.pi/BOX
CUT = 112


def modes(seed, meta, tables):
    w = rfftn(np.random.default_rng([20261218, 293, seed]).standard_normal((N,)*3))/N**1.5
    f = np.rint(np.fft.fftfreq(N)*N).astype(int)
    sq = f[:,None,None]**2+f[None,:,None]**2+np.arange(N//2+1)[None,None,:]**2
    idx = np.where((sq>0)&(sq<=CUT**2))
    s = sq[idx]
    coord = (f[idx[0]],f[idx[1]],idx[2])
    k = F*np.sqrt(np.arange(1,CUT**2+1))
    amp = np.sqrt(meta["force_pnorm"]*F**3*k**meta["nspec"])
    components = []
    for table,col in zip(tables,(2,6),strict=True):
        components.append(w[idx]*(amp*spline(table,col,k))[s-1])
    return coord,s,*components


def calculate(n,packed,sites=None):
    coord,s,baryon,matter = packed
    step = n//N
    assert n in (N,2*N)
    short = s>=16
    half = np.zeros((n,n,n//2+1),complex)
    def real(values):
        half[coord] = n**3*values
        return irfftn(half)
    if sites is None:
        # One fixed physical smoothing scale. The threshold uses the realized rms.
        density = real(baryon*short*np.exp(-.5*(F*R)**2*s))
        sigma = density.std()
        assert sigma>0
        sites = np.argwhere((density>=2*sigma)&(density==maximum_filter(density,3,mode="wrap")))
        assert len(sites)>0
        del density
    center = sites*step
    f = 2*np.pi*np.fft.fftfreq(n,d=BOX/n)
    k = (f[:,None,None],f[None,:,None],f[None,None,:n//2+1])
    k2 = sum(v**2 for v in k)
    k2[0,0,0] = np.inf
    k2[n//2,:,:] = k2[:,n//2,:] = k2[:,:,n//2] = np.inf
    def acceleration(delta):
        src = 1j*C*delta/(H*F*s)
        return [real(v*src) for v in coord]
    def inward(g):
        return sum(v[tuple((center-d).T)]-v[tuple(((center+d)%n).T)]
                   for v,d in zip(g,step*np.eye(3,dtype=int)))/6
    def qumond(g):
        return inward(solve(g,np.zeros(3),k,k2))
    def linear(delta):
        # Independent finite-separation Fourier kernel, without projecting a vector field.
        return real(delta*C*sum(v*np.sin(F*R*v) for v in coord)/(3*H*F*s))[tuple(center.T)]
    lcdm = inward(acceleration(matter*(.315/OMEGA)))
    np.testing.assert_allclose(lcdm,linear(matter*(.315/OMEGA)),atol=1.e-13,rtol=1.e-10)
    g = acceleration(baryon*short)
    ns = inward(g)
    qs = qumond(g)
    del g
    g = acceleration(baryon*(~short))
    nl = inward(g)
    ql = qumond(g)
    ext = np.sqrt(sum(v[tuple(center.T)]**2 for v in g))
    del g
    g = acceleration(baryon)
    net = qumond(g)
    np.testing.assert_allclose(ns+nl,inward(g),rtol=1.e-10,atol=1.e-14)
    np.testing.assert_allclose(ns+nl,linear(baryon),rtol=1.e-10,atol=1.e-14)
    out = dict(newton_short=ns,newton_long=nl,lcdm=lcdm,q_short=qs,q_long=ql,q_total=net,
               q_increment=net-ql,external=ext)
    assert all(np.isfinite(v).all() for v in out.values())
    return sites,out


def stats(d):
    sel = d["q_short"]>0
    ratio = d["q_increment"][sel]/d["q_short"][sel]
    return dict(count=len(sel),positive_short=int(sel.sum()),outward=int((d["q_total"]<0).sum()),
                outward_increment=int((d["q_increment"]<0).sum()),
                outward_newton=int((d["newton_short"]+d["newton_long"]<0).sum()),
                outward_lcdm=int((d["lcdm"]<0).sum()),
                opposite_lcdm=int((d["lcdm"]*d["q_total"]<0).sum()),
                response_percentiles=np.percentile(ratio,[10,50,90]).tolist() if len(ratio) else [],
                external_median=float(np.median(d["external"])))


def main(q,l):
    meta = json.loads((q/"normalization.json").read_text())
    np.testing.assert_allclose([meta["omega_m"],meta["redshift"],meta["h"]],[OMEGA,99,H])
    tables = [np.loadtxt(root/"transfer_z99.dat") for root in (q,l)]
    cases = []
    for seed in range(8):
        packed = modes(seed,meta,tables)
        sites,data = calculate(N,packed)
        row = dict(seed=seed,sites=sites.tolist(),fields={k:v.tolist() for k,v in data.items()},stats=stats(data))
        print(seed,row["stats"],file=sys.stderr,flush=True)
        if seed==0:
            _,fine = calculate(2*N,packed,sites)
            row["fine"] = {k:v.tolist() for k,v in fine.items()}
            for name in ("lcdm","newton_short","newton_long","external"):
                np.testing.assert_allclose(fine[name],data[name],atol=1.e-13,rtol=1.e-10)
            row["convergence"] = {k:dict(rel_l2=float(np.linalg.norm(v-data[k])/np.linalg.norm(v)),
                                            flips=int((v*data[k]<0).sum())) for k,v in fine.items()}
            print(row["convergence"],file=sys.stderr,flush=True)
        cases.append(row)
        del packed
    totals = stats({k:np.concatenate([r["fields"][k] for r in cases]) for k in cases[0]["fields"]})
    print(totals,file=sys.stderr,flush=True)
    print(json.dumps(dict(box=BOX,radius=R,cutoff=CUT,totals=totals,cases=cases),indent=2,allow_nan=False))


if __name__=="__main__":
    with set_workers(4):
        main(*map(Path,sys.argv[1:]))
