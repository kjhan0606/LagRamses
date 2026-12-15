"""Synthetic recovery of the selected UGC 07524 velocity modes on a thin disc."""
import csv
import sys
from pathlib import Path
import numpy as np
from sparc_matched import coefficients, write_csv

BASE = Path(__file__).parents[1]/"results/sparc_beams_1753847/products"


def response(r, inc, fwhm, n, sectors, width):
    # Gaussian RBF interpolant with unit peak sampled at the selected rings.
    w = coefficients(r)
    target = w / np.max(abs(w))
    sigma = width * np.median(np.diff(r.reshape(2,3),axis=1))
    def basis(rad):
        return np.exp(-.5*((rad[...,None]-r)/sigma)**2)
    amp = np.linalg.solve(basis(r),target)
    az = np.arange(sectors)*2*np.pi/sectors
    c = np.cos(az)
    d = np.arange(-5*n,5*n+1)/n if fwhm else np.zeros(1)
    dx,dy = np.meshgrid(d,d)
    kernel = np.exp(-.5*(dx**2+dy**2)).ravel()
    beam = fwhm/np.sqrt(8*np.log(2))
    # Absorb the common sin(i) deprojection into all velocities.
    outputs = []
    for radius in r:
        x = radius*c[:,None]+beam*dx.ravel()
        y = radius*np.sin(az[:,None])+beam*dy.ravel()/np.cos(inc)
        rad = np.hypot(x,y)
        u,v = x/rad,y/rad
        bump = basis(rad)@amp
        # Circular perturbation, one-sided tangential flow, bisymmetric
        # tangential streaming and the complementary radial streaming.
        signals = np.stack((u,u*u,u*(u*u-v*v),v*(2*u*v)),axis=-1)*bump[...,None]
        row = []
        for flux in (np.ones_like(rad),np.exp(-rad/4),np.exp(-rad/4)*(1+.5*u)):
            weights = kernel*flux
            los = np.einsum("ij,ijk->ik",weights,signals)/weights.sum(axis=1)[:,None]
            np.testing.assert_allclose(los[:,0],los[:,2]+los[:,3],atol=1e-11)
            row.append((c@los)/(c@c))
        outputs.append(row)
    recovered = np.einsum("i,ijk->jk",w,np.asarray(outputs))/(w@target)
    np.testing.assert_allclose(recovered[:2,1],0,atol=1e-11)
    if not fwhm:
        np.testing.assert_allclose(recovered, np.tile([1,0,.5,.5],(3,1)),atol=1e-11)
    return recovered


def run(out):
    with (BASE/"pairs.csv").open() as f:
        pairs = [p for p in csv.DictReader(f) if p["galaxy"]=="UGC07524"]
    assert len(pairs)==10
    rows = []
    for index,p in enumerate(pairs,1):
        r = np.array([float(p[f"r{i}"]) for i in range(1,7)])
        for width in (.35,.7):
            for arc in (0,10,30):
                args = r,np.deg2rad(float(p["inc"])),arc*float(p["distance"])/206.264806
                coarse = response(*args,3,32,width)
                fine = response(*args,6,64,width)
                delta = np.max(abs(fine-coarse))
                assert np.isfinite(fine).all() and delta<.001, (index,width,arc,delta)
                for tracer,(rot,m1,tan,rad) in zip(("flat","exp","asym"),fine):
                    rows.append(dict(pair=index,inner=r[1],outer=r[4],stride=p["stride"],
                                     width=width,fwhm=arc,tracer=tracer,circular=rot,
                                     m1_tan=m1,m2_tan=tan,m2_rad=rad,max_change=delta))
    out.mkdir()
    write_csv(out/"transfer.csv",rows)
    summary = []
    for arc in (10,30):
        for width in (.35,.7):
            for stride in (1,2):
                sub = [p for p in rows if (p["fwhm"],p["width"],int(p["stride"]))==(arc,width,stride)]
                v = [p["circular"] for p in sub]
                summary.append(dict(arc=arc,width=width,stride=stride,min_gain=min(v),max_gain=max(v),
                                    max_abs_m1=max(abs(p["m1_tan"]) for p in sub),
                                    max_change=max(p["max_change"] for p in sub)))
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    run(Path(sys.argv[1]))
