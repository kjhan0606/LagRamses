"""Decompose projected ring velocities at fixed sky positions in the FIRE discs."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from sky import SI, basis, check, contrast, dx, gas_data, infer, n, unit, write


def delta(log_values):
    return log_values[..., 6:].mean(axis=-1) - log_values[..., :6].mean(axis=-1)


def velocity_terms(circular, increments):
    t = increments.sum(axis=0)/circular
    assert t.min() > -1.
    log_weight = np.divide(np.log1p(t), t, out=np.ones_like(t), where=t != 0.)
    out = delta(2/np.log(10)*log_weight*increments/circular)
    np.testing.assert_allclose(out.sum(), contrast(circular+increments.sum(axis=0), circular), atol=1.e-13)
    return out


def fit_speeds(light, moments, r, f):
    mask = (r >= 7) & (r < 14)
    ring = np.floor(2*(r[mask]-7)).astype(int)
    coeff = f[mask]
    # Identical selection for signed component moments, including negative increments.
    den = np.bincount(ring, weights=light[mask]*coeff**2, minlength=14)
    assert den.min() > 0
    return np.stack([np.bincount(ring, weights=m[mask]*coeff, minlength=14)/den for m in moments])


def run():
    check()
    np.testing.assert_allclose(velocity_terms(np.ones(14), np.zeros((3,14))), 0.)
    host = Path("host.txt").read_text().strip()
    audit = json.loads(Path("audit.json").read_text())
    ref = np.genfromtxt("original.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
    t = ref[ref["n"] == 512]
    assert (t["host"] == host).all()
    radii = np.r_[0., t["r"]]
    vc = np.r_[0., np.sqrt(t["r"]*t["native"]/SI)]
    vq = np.r_[0., np.sqrt(t["r"]*t["Q"]/SI)]
    old = np.genfromtxt("reference_rings.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
    assert (old["host"] == host).all() and len(old) == 8*3*3*2*14
    gas = gas_data(host, audit)
    axis = np.array(audit["gas_axis"])
    e = unit(np.cross(axis, np.eye(3)[np.argmin(abs(axis))]))
    xyz, w, vel = gas[:, :3], gas[:, 3]*gas[:, 7], gas[:, 4:7]
    z = xyz@axis
    planar = xyz-z[:, None]*axis
    cyl = np.linalg.norm(planar, axis=1)
    assert cyl.min() > 0
    radial = planar/cyl[:, None]
    vr = np.einsum("ij,ij->i", vel, radial)
    vz = vel@axis
    vphi = np.einsum("ij,ij->i", vel, np.cross(axis, radial))
    base = np.interp(cyl, radii, vc)
    other = np.interp(cyl, radii, vq)
    rows, speeds = [], []
    for az in range(0,360,45):
        a = np.deg2rad(az)
        X = np.cos(a)*e+np.sin(a)*np.cross(axis,e)
        Y = np.cross(axis,X)
        u, yp = xyz@X, xyz@Y
        for inc in (45,60,75):
            c, s = np.cos(np.deg2rad(inc)), np.sin(np.deg2rad(inc))
            v = xyz@(c*Y-s*axis)
            los = vel@(s*Y+c*axis)
            f = s*u/cyl
            Rthin = np.hypot(u, v/c)
            projected = s*u/np.maximum(Rthin,1.e-12)*np.interp(Rthin,radii,vc)
            components = (f*(vphi-base), s*yp/cyl*vr, c*vz)
            np.testing.assert_allclose(f*base+sum(components), los, rtol=2.e-9, atol=2.e-8)
            pos = np.floor(np.column_stack((u,v))/dx+n/2).astype(int)
            assert pos.min() >= 0 and pos.max() < n
            flat = pos[:,0]*n+pos[:,1]
            def image(val):
                return np.bincount(flat, weights=w*val, minlength=n*n).reshape(n,n)
            flux = image(1.)
            rt, ft = basis(inc, 0.)
            src = np.stack([flux, image(los), image(f*base), image(f*other),
                            flux*ft*np.interp(rt,radii,vc), image(projected), *map(image,components)])
            for beam in (.5,1.,2.):
                sigma = beam/np.sqrt(8*np.log(2))
                def blur(arr):
                    return gaussian_filter(arr, (0,sigma/dx,sigma/dx), mode="constant")
                light, *data = blur(src)
                for geo, angles in (("true",(inc,0.)), ("light",infer(light,sigma))):
                    assert angles is not None
                    r, p = basis(*angles)
                    thin = blur(np.stack([flux*p*np.interp(r,radii,curve) for curve in (vc,vq)]))
                    measured = fit_speeds(light, [*data,*thin], r,p)
                    g, cn, cq, pixel, sub, vt, radial_v, vertical_v, tn, tq = measured
                    assert min(v.min() for v in (g,cn,cq,pixel,sub,tn,tq)) > 0
                    np.testing.assert_allclose(g,cn+vt+radial_v+vertical_v, atol=1.e-9,rtol=0.)
                    prev = old[(old["az"]==az)&(old["inc"]==inc)&(old["beam"]==beam)&(old["geometry"]==geo)]
                    np.testing.assert_array_equal(prev["r"], np.arange(7.25,14.,.5))
                    for key, curve in zip(("gas","injected_N","injected_Q","thin_N","thin_Q"),
                                          (g,cn,cq,tn,tq),strict=True):
                        np.testing.assert_allclose(curve,prev[key],atol=1.e-8,rtol=0.)
                    orient, sampling, height = contrast(pixel,tn), contrast(sub,pixel), contrast(cn,sub)
                    azimuth, inflow, vertical = velocity_terms(cn, np.stack((vt,radial_v,vertical_v)))
                    error = (orient+sampling+height+azimuth+inflow+vertical)-contrast(g,tn)
                    assert abs(error) < 1.e-11
                    tag = dict(host=host,az=az,inc=inc,beam=beam,geometry=geo)
                    rows.append(dict(**tag,orientation=orient,pixel=sampling,height=height,
                                     azimuthal=azimuth,radial=inflow,vertical=vertical,
                                     geometry_total=contrast(cn,tn), motion_total=contrast(g,cn),
                                     total=contrast(g,tn),thin_gap=contrast(tn,tq),true_gap=contrast(cn,cq),
                                     error=error))
                    for i, radius in enumerate(prev["r"]):
                        speeds.append(dict(**tag,r=radius,true_pixel=pixel[i],true_subpixel=sub[i],
                                           azimuthal=vt[i],radial=radial_v[i],vertical=vertical_v[i]))
        print(host,"verified azimuth",az,flush=True)
    assert len(rows)==144 and len(speeds)==2016
    write("terms",rows)
    write("increments",speeds)
    print("MW_SPLIT_VERIFIED")


if __name__ == "__main__":
    run()
