"""Test finite stellar deposition widths on the measured NGC 2403 mass model."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import convolve1d

from ngc2403_fr02_periodic_boxes import solve_disc, FOUR_PI, slabs
from ngc2403_radial_contrast import contrast_weights


def kernel(width):
    # Integrate a unit donor cell against a normalized box and then over
    # each receiving cell. The overlap at a fixed displacement is triangular.
    if width == 0:
        return np.ones(1)
    def integral(x):
        return np.where(x < 0, .5*np.clip(x+1,0,1)**2, 1-.5*np.clip(1-x,0,1)**2)
    k = int(np.ceil(width/2))
    x = np.arange(-k,k+1)
    w = (integral(x+width/2)-integral(x-width/2))/width
    np.testing.assert_allclose(w, w[::-1], atol=1e-14)
    assert w.min() >= 0 and abs(w.sum()-1) < 1e-14
    return w


def smooth(a, width):
    w = kernel(width)
    b = a
    for axis in range(a.ndim):
        b = convolve1d(b,w,axis=axis,mode="reflect")
    np.testing.assert_allclose(b.sum(), a.sum(), rtol=1e-12, atol=0)
    return b


def stellar(stars, c, width):
    # One octant of a reflection-symmetric periodic 64 kpc box. The input
    # grid is finer than either force mesh, including for the zero-width run.
    n = 2048
    dx = .5/n
    x = (np.arange(n)+.5)*dx
    sigma = np.interp(np.hypot(x[:,None],x[None,:]), *stars.T, right=0)
    height = c["star_exp_scaleheight_code"]
    z = np.exp(-(x-.5*dx)/height)*(-np.expm1(-dx/height))/(2*dx)
    return smooth(sigma,width/(64000*dx)), smooth(z,width/(64000*dx))


def source(stellar_map, gas, c, ml, n, *, dx):
    s,z = stellar_map
    factor = len(z)//n
    assert factor*n == len(z)
    sigma = s.reshape(n,factor,n,factor).mean(axis=(1,3))*ml/c["stellar_mass_to_light"]
    vertical = z.reshape(n,factor).mean(axis=1)
    x = (np.arange(n)+.5)*dx
    r = np.hypot(x[:,None],x[None,:])
    lo,hi = c["gas_taper_start_code"], c["gas_taper_end_code"]
    sg = np.interp(r,*gas.T)*np.clip((hi-r)/(hi-lo),0,1)
    h = c["gas_exp_scaleheight_code"]
    zg = np.exp(-(x-.5*dx)/h)*(-np.expm1(-dx/h))/(2*dx)
    def rhs():
        a = np.empty((n,n,n))
        for sl in slabs(n):
            a[sl] = FOUR_PI*(sigma[sl,:,None]*vertical + sg[sl,:,None]*zg)
        return a
    return rhs, [8*dx**3*u.sum()*v.sum() for u,v in ((sigma,vertical),(sg,zg))]


def main():
    np.testing.assert_array_equal(kernel(2), [.25,.5,.25])
    np.testing.assert_array_equal(kernel(.5), [.0625,.875,.0625])
    p = Path("inputs")
    c = json.loads((p/"source_contract.json").read_text())
    unit_time = json.loads((p/"units.json").read_text())["newtonian_fields"][0]["unit_time_s"]
    stars,gas = [np.loadtxt(p/f,skiprows=1) for f in ("star_profile_code.dat","hi_profile_code.dat")]
    assert c["stellar_mass_to_light"]==.5
    base = np.genfromtxt(p/"base.csv",delimiter=",",names=True)
    records = []
    with open("curves.csv","x") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow("ml dx_pc width_pc radius_kpc baryon_kms qumond_kms nfw_kms".split())
        for n in {"standard": (256,512), "fine": (1024,)}[sys.argv[1] if len(sys.argv)>1 else "standard"]:
            dx = .5/n
            for ml in (.5,.7):
                previous = base[(base["ml"]==ml)&(base["dx_pc"]==64000*dx)]
                r = previous["radius_kpc"]
                assert len(r)==64
                idx = np.searchsorted(r, [1.77,2.18,2.57])
                np.testing.assert_array_equal(r[idx], [1.77,2.18,2.57])
                _,weights = contrast_weights(np.log10(r[idx]),1)
                w, = weights
                dm2 = previous["nfw_kms"]**2-previous["baryon_kms"]**2
                assert (dm2>0).all()
                if n==256:
                    _,bref,qref = solve_disc(stars,gas,c,ml,n,r,unit_time,8,dx=dx)
                    np.testing.assert_allclose(bref,previous["baryon_kms"],rtol=1e-10)
                    np.testing.assert_allclose(qref,previous["qumond_kms"],rtol=1e-10)
                for width in (0.,100e6/.6736/2**21,100e6/.6736/2**20,100e6/.6736/2**19):
                    mass,b,q = solve_disc(stellar(stars,c,width),gas,c,ml,n,r,unit_time,8,
                                          dx=dx,source_builder=source)
                    v = np.array([b,q,np.sqrt(b*b+dm2)])
                    assert np.isfinite(v).all() and (v>0).all()
                    contrasts = np.log10(v[:,idx]**2/r[idx])@w
                    gap = contrasts[1]-contrasts[2]
                    if width==0:
                        m0,v0,g0 = mass,v,gap
                    np.testing.assert_allclose(mass,m0,rtol=1e-12,atol=0)
                    records.append(dict(ml=ml,dx_pc=64000*dx,width_pc=width,mass_code=mass,
                        contrasts=contrasts.tolist(), gap=gap, gap_change=gap-g0,
                        fractional_change=(gap-g0)/abs(g0),
                        max_kms=abs(v-v0).max(axis=1).tolist(),
                        triplet_kms=abs(v[:,idx]-v0[:,idx]).max(axis=1).tolist()))
                    for radius, speeds in zip(r,v.T):
                        writer.writerow([ml,64000*dx,width,radius,*speeds])
                    stream.flush()
    Path("summary.json").write_text(json.dumps(records,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
