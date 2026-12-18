"""Measure radial averaging of published baryonic accelerations at fixed SPARC triplets."""
import csv
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.interpolate import PchipInterpolator

from ngc2403_radial_contrast import contrast_weights

BOX = 100000 / .6736
MLS = (.3,.5,.7)
LEVELS = range(14,23)
PILOTS = ("NGC2403","NGC7793","DDO154")
nodes, weights = np.polynomial.legendre.leggauss(3)


def means(r, g, targets, width):
    # Integrate R g(R) exactly for each polynomial segment (degree <=4).
    bounds = [(a-width/2,a+width/2) for a in targets]
    if bounds[0][0]<r[0] or bounds[-1][1]>r[-1]:
        return None
    pchip = PchipInterpolator(r,g,axis=1,extrapolate=False)
    out = []
    for lo,hi in bounds:
        knots = np.r_[lo,r[(lo<r)&(r<hi)],hi]
        h = np.diff(knots)[:,None]/2
        x = knots[:-1,None]+h*(nodes+1)
        w = x*h*weights
        linear = np.array([np.interp(x,r,v) for v in g])
        out.append((np.stack((linear,pchip(x)))*w).sum(axis=(2,3))/w.sum())
    return np.stack(out,axis=-1)


def measure(z, name, spec):
    # Columns 1 and 2 (observed speed and its error) are excluded.
    lines = z.read(name).splitlines()
    r,gas,disk,bulge = np.loadtxt(lines,usecols=(0,3,4,5),unpack=True)
    v2 = gas*abs(gas)+np.array(MLS)[:,None]*disk*abs(disk)+.7*bulge*abs(bulge)
    g = v2/r
    radii = np.array([float(spec[f"r_{k}_kpc"]) for k in ("left","center","right")])
    ind = np.searchsorted(r,radii)
    np.testing.assert_array_equal(r[ind],radii)
    _,wt = contrast_weights(np.log10(radii),1)
    ref = (np.log10(g[:,ind])*wt).sum(axis=-1)
    np.testing.assert_allclose(ref,[float(spec[f"contrast_ml0{i}_dex"]) for i in (3,5,7)],atol=1e-12,rtol=0)
    for level in LEVELS:
        dx = BOX/2**level
        for cells in (1,2,4):
            x = means(r,g,radii,dx*cells)
            row = dict(galaxy=spec["galaxy"],level=level,dx_kpc=dx,cells=cells,
                       min_gap_kpc=np.diff(radii).min(),min_abs_dex=min(abs(ref)))
            if x is None:
                yield dict(row,status="edge")
            elif np.any(x<=0):
                yield dict(row,status="nonpositive")
            else:
                delta = (np.log10(x)*wt).sum(axis=-1)
                error = abs(delta-ref)
                yield dict(row,status="covered",max_abs_dex=error.max(),max_fraction=(error/abs(ref)).max(),
                           min_ratio=(delta/ref).min(),max_ratio=(delta/ref).max(),
                           interpolation_spread_dex=abs(delta[0]-delta[1]).max())


r = np.array([.1,.2,.5,.7,1.1,1.7,2.3])
t = r[2:5]
test = means(r,np.stack([r,r*0+2,r*0+1]),t,.38)
np.testing.assert_allclose(test[:,0],np.tile(t+.38**2/(12*t),(2,1)),atol=1e-14,rtol=0)
np.testing.assert_allclose(test[:,1],2.,atol=1e-14,rtol=0)
assert means(r,np.stack([r]*3),t,1.) is None
with open("ranking.csv") as stream, ZipFile("Rotmod_LTG_official.zip") as z:
    names = {Path(n).name:n for n in z.namelist()}
    rows = [row for spec in csv.DictReader(stream) for row in measure(z,names[spec["galaxy"]+"_rotmod.dat"],spec)]
assert len(rows)==43*len(LEVELS)*3
with open("windows.csv","x") as f:
    writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
    writer.writeheader()
    writer.writerows(rows)
summary = []
for level in LEVELS:
    for cells in (1,2,4):
        selected = {r["galaxy"]:r for r in rows if (r["level"],r["cells"])==(level,cells)}
        assert len(selected)==43
        covered = [r for r in selected.values() if r["status"]=="covered"]
        summary.append(dict(level=level,cells=cells,covered=len(covered),
            edge=sum(r["status"]=="edge" for r in selected.values()),
            sign=sum(bool(r["min_ratio"]>0) for r in covered),
            within_10pct=sum(bool(r["max_fraction"]<=.1) for r in covered),
            within_01dex=sum(bool(r["max_abs_dex"]<=.01) for r in covered),
            pilots={k:selected[k].get("max_fraction",selected[k]["status"]) for k in PILOTS}))
# Quote the first level passing every finer window too, to avoid accidental cancellation.
with open("required.csv","x") as f:
    writer=csv.writer(f)
    writer.writerow(["galaxy","cells","first_covered","first_10pct","first_0p01dex"])
    for name in sorted(selected):
        for cells in (1,2,4):
            curve=[r for r in rows if r["galaxy"]==name and r["cells"]==cells]
            assert [r["level"] for r in curve]==list(LEVELS)
            def first(key=None,limit=None):
                for i,item in enumerate(curve):
                    if all(v["status"]=="covered" and (not key or v[key]<=limit) for v in curve[i:]):
                        return item["level"]
                return ""
            writer.writerow([name,cells,first(),first("max_fraction",.1),first("max_abs_dex",.01)])
print(json.dumps(summary,indent=2,allow_nan=False))
