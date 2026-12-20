"""Project the planar potential gradient perpendicular to a single spherical companion."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from peak_ddo154_rings import KPC, r, sample_planes

D = 32.  # kpc along the positive x axis in peak_ddo154_tide.f90


def geometry(theta):
    u = np.stack([np.cos(theta), np.sin(theta)], axis=-1)
    xy = r[:, None, None]*u
    # Not a unit vector. The length is needed to leave only m=1 for a radial field.
    n = np.stack([xy[..., 1]/D, 1-xy[..., 0]/D], axis=-1)
    w = 2*n*np.sin(2*theta)[None, :, None]
    np.testing.assert_allclose(np.mean(np.sum(w*w, axis=-1), axis=1), 2*(1+(r/D)**2), rtol=1e-13)
    return u, xy, w


def moment(g, w):
    return np.mean(np.sum(g*w, axis=-1), axis=1)


def residual(s, norm):
    # A constant tidal tensor contributes k R^2 to S_2. Minimize the
    # Cauchy-Schwarz lower bound on the equal-ring mean square error.
    weight = norm*np.sqrt(2*(1+(r/D)**2))
    t = r**2/weight
    k = np.dot(s/weight, t)/np.dot(t, t)
    rem = s-k*r**2
    return k, rem, float(np.sqrt(np.mean((rem/weight)**2)))


def control():
    angle = np.arange(512)*2*np.pi/512
    u, xy, w = geometry(angle)
    delta = xy-[D, 0.]
    s = np.linalg.norm(delta, axis=-1)
    # The primary need not follow a specified radial profile.
    central = u*(1+r[:,None,None]**.5)
    companion = delta*(1+s[...,None]**.7)**-1
    fields = central+companion+[.7,-.14]
    np.testing.assert_allclose(moment(fields,w),0.,rtol=0,atol=1e-14)
    tide = xy @ np.array([[.4,-.8],[-.8,-.6]])
    z = moment(fields+tide,w)
    np.testing.assert_allclose(z,r**2/(2*D),rtol=0,atol=1e-14)
    _, rem, floor = residual(z, np.ones_like(r))
    assert np.max(abs(rem)) < 1e-14 and floor < 1e-14
    # A spatially varying tide is outside the null family.
    injected = np.array([0.,1.])*np.sin(2*angle)[:,None]
    np.testing.assert_allclose(moment(fields+tide+injected,w)-z,1.,rtol=0,atol=1e-14)
    _, _, bound = residual(moment(fields+tide+injected,w),np.ones_like(r))
    assert .01 < bound <= 1/np.sqrt(2)
    return dict(linear_tide_error=float(np.max(abs(rem))), injected_bound=bound)


def one_mesh(path, expected):
    vectors, theta, direction, length, time, density, tests, dx, box, edge, _ = sample_planes(path)
    conversion = length/time**2/100
    assert (dx*box*1000,box,edge)==expected
    assert tests[1,3]>0 and 0.0029<tests[1,3]<0.0031
    u, xy, w = geometry(theta)
    np.testing.assert_array_equal(direction,u)
    norm = np.mean(np.sum(vectors["disc"][:,:,1]*u,axis=-1),axis=1)*conversion
    assert np.all(norm>0)
    output = {}
    for j,model in enumerate(("newton","qumond")):
        g = {name:v[:,:,j]*conversion for name,v in vectors.items() if name in ("disc","one","uniform","disc_one")}
        g["interaction"] = g["disc_one"]-g["disc"]-g["one"]
        for name, field in g.items():
            value = moment(field,w)
            k, rem, bound = residual(value,norm)
            angular = abs(moment(field[:,::2],w[:,::2])-value)/norm
            output[model+"_"+name] = dict(s2_ms2=value, normalized=value/norm,
                after_tide=rem/norm, fitted_k=k, bound=bound, max_angular_change=float(angular.max()))
    assert np.max(abs(output["newton_interaction"]["normalized"]))<1e-5
    return dict(dx_pc=expected[0],box_kpc=box,edge_kpc=edge,disc_mean_ms2=norm,fields=output)


if __name__ == "__main__":
    checks = control()
    settings = {1792330:(250,256,8.5),1792331:(125,256,8.5),
                1792364:(250,256,10.5),1792365:(250,512,8.5),1792490:(62.5,256,8.5)}
    runs = {}
    for path in map(Path,sys.argv[1:]):
        job = int(path.name.rsplit("_",1)[1])
        runs[job] = one_mesh(path,settings[job])
    assert set(runs) in (set(settings),set(settings)-{1792490})
    with open("rings.csv","x",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(["job","field","radius_kpc","disc_mean_ms2","s2_ms2","normalized","after_tide"])
        for job,case in runs.items():
            for name,m in case["fields"].items():
                for row in zip(r,case["disc_mean_ms2"],m["s2_ms2"],m["normalized"],m["after_tide"],strict=True):
                    writer.writerow([job,name,*row])
                print(job,name,"outer",m["normalized"][-1],"bound",m["bound"],"angular",m["max_angular_change"])
    Path("summary.json").write_text(json.dumps(dict(control=checks,radii_kpc=r,runs=runs),indent=2,
        default=lambda a:a.tolist(),allow_nan=False)+"\n")
