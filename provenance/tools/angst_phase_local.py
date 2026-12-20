"""Control for the order of applying a local force prescription and taking a ring mean."""
from pathlib import Path
from itertools import product
import json

import numpy as np
from scipy.ndimage import map_coordinates
from vla_angst_metadata import read_csv, write_csv

# Force units here are 10^-10 m/s^2.
radii = np.array([40,72,104])
phi = np.arange(360)*np.pi/180
radial = np.array([np.cos(phi),np.sin(phi)])[:,None,:]
tangent = np.array([-np.sin(phi),np.cos(phi)])[:,None,:]
phase = read_csv(Path("phase/rings.csv"))
geo = read_csv(Path("geometry/results.csv"))
angles = ("1_25p5","1_26p5","2_25p5","2_26p5")
configs = list(product(angles,("0.2","0.0")))


def nu(g):
    assert np.min(g)>0
    return .5*(1+np.sqrt(1+4*1.2/g))


def project(plane, dx):
    points = (radial*radii[:,None]+320)/dx-.5
    xy = np.stack([map_coordinates(c,points,order=1) for c in plane])
    polar = np.stack([-(xy*radial).sum(0),(xy*tangent).sum(0)])
    np.testing.assert_allclose((polar**2).sum(0),(xy**2).sum(0),atol=1e-13,rtol=0)
    return polar


def local(polar):
    inward = polar[0]
    mean = inward.mean(1)
    amplitude = np.hypot(*polar)
    # The radial-only prescription requires positive inward forces on all rays.
    radial_only = np.array([np.mean(row*nu(row)) if np.min(row)>0 else np.nan for row in inward])
    return dict(ring=mean*nu(mean),vector=np.mean(inward*nu(amplitude),axis=1),
                radial=radial_only)


def solve(mode,folder):
    out = []
    pairs = configs if mode=="base" else configs[:1]
    with np.load(Path(folder)/"planes.npz") as planes, np.load(Path(folder)/"rays.npz") as rays:
        dx = int(planes["dx"])
        assert dx==dict(base=8,fine=4)[mode]
        np.testing.assert_array_equal(rays["radii"],radii)
        for (iso,thick),name in product(pairs,("DDO99","DDO190")):
            B = {}
            Q = {}
            for ml in (.5,.7):
                key = f"{iso}_{thick}_{name}_{ml}_0"
                bar,qumond = [project(f,dx) for f in planes[key]]
                np.testing.assert_allclose([bar[0],qumond[0]],rays[key][:2],atol=2e-12,rtol=0)
                B[ml] = bar
                Q[ml] = qumond[0].mean(1)
            # Only Newtonian accelerations are linear in the mass-to-light ratio.
            light = (B[.7]-B[.5])/.2
            gas = B[.5]-.5*light
            sym = np.mean([np.roll(gas,k,axis=2) for k in range(0,360,90)],axis=0)
            for ml in B:
                original = B[ml]
                altered = ml*light+sym
                np.testing.assert_allclose(original[0].mean(1),altered[0].mean(1),atol=1.e-13,rtol=0)
                before,after = local(original),local(altered)
                np.testing.assert_allclose(before["ring"],after["ring"],atol=1.e-13,rtol=0)
                for j,r in enumerate(radii):
                    if mode=="base":
                        entry, = [v for v in geo if (v["iso"],v["thickness"],v["weighting"],v["name"],
                                v["ml"],v["arcsec"])==(iso,thick,"natural",name,str(ml),str(r))]
                        q = float(entry["qumond"])/100
                        delta = float(entry["original_minus_average"])/100
                    else:
                        entry, = [v for v in phase if (v["mode"],v["galaxy"],v["ml"],v["change"],
                            v["arcsec"])==(mode,name,str(ml),"gas4",str(r))]
                        delta = float(entry["dq"])/100
                        q = float(entry["q"])/100+delta
                    np.testing.assert_allclose(q,Q[ml][j],rtol=0,atol=1.e-12)
                    np.testing.assert_allclose(original[0,j].mean(),float(entry["bar" if mode=="base" else "gbar"])/100,
                                               rtol=0,atol=1.e-12)
                    p = dict(galaxy=name,mode=mode,iso=iso,thickness=thick,ml=ml,arcsec=int(r),
                             q=q,qumond=delta/q,minimum=min(original[0,j].min(),altered[0,j].min()))
                    for k in before:
                        effect = (before[k][j]-after[k][j])/q
                        if not np.isfinite(effect):
                            assert k=="radial" and p["minimum"]<=0
                            p[k] = p["residual_"+k] = ""
                        else:
                            p[k] = effect
                            p["residual_"+k] = delta/q-effect
                    out.append(p)
    return out


rows = solve("base","1764066")+solve("fine","1764067")
assert len(rows)==108
write_csv(Path("local.csv"),rows)
result = []
for name,r in product(("DDO99","DDO190"),radii):
    sub = [v for v in rows if v["galaxy"]==name and v["arcsec"]==r and v["mode"]=="base"]
    assert len(sub)==16
    item = dict(name=name,radius=int(r),invalid_radial=sum(int(p["minimum"]<=0) for p in sub))
    for k in ("qumond","radial","vector","residual_radial","residual_vector"):
        values = [100*v[k] for v in sub if v[k]!=""]
        item[k] = [min(values),max(values)] if values else []
    result.append(item)
print(json.dumps(result,indent=2,allow_nan=False))
