"""Conditional forecast at SPARC radii with recorded speed errors, without fitting velocities."""
import csv
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.interpolate import PchipInterpolator
from ngc2403_mesh_shape import replace_fields
from ngc2403_joint_shape import ring_covariances

with ZipFile("Rotmod_LTG_official.zip") as z:
    name, = [p for p in z.namelist() if Path(p).name=="NGC2403_rotmod.dat"]
    with z.open(name) as stream:
        radii, errors = np.loadtxt(stream, usecols=(0, 2), unpack=True)
t = np.genfromtxt("reference.tsv", names=True)
p = np.genfromtxt("response.tsv", names=True)
rr = t["r"]
mask = (radii >= rr.min()) & (radii <= rr.max())
r, e = radii[mask], errors[mask]
assert len(r)==14 and min(e)>0
idx = np.searchsorted(r, [1.77, 2.18, 2.57])
np.testing.assert_allclose(r[idx], [1.77, 2.18, 2.57])
f = np.log(r[idx[1]]/r[idx[0]])/np.log(r[idx[2]]/r[idx[0]])
w = np.zeros_like(r)
w[idx] = [f-1, 1, -f]
X = np.column_stack((np.ones(len(r)), np.log(r/2.18)))
np.testing.assert_allclose(w@X, 0, atol=1e-14)
rings = np.genfromtxt("rings.csv", delimiter=",", names=True)
fields = {}
for ml in (.5, .7):
    for mesh in (2048, 4096):
        replace_fields(rings, json.loads(Path(f"mesh_{ml}.json").read_text()), ml, mesh)
        sample = rings[(rings["stellar_ml"]==ml)&(rings["radius_kpc"]>=rr.min())&(rings["radius_kpc"]<=rr.max())]
        np.testing.assert_array_equal(sample["radius_kpc"], r)
        np.testing.assert_array_equal(sample["sigma_vobs"], e)
        fields[f"FR02_ml{ml}_{mesh}"] = (sample["vqumond"], sample["vnfw"])


def project(delta, cov, basis):
    L = np.linalg.cholesky(cov)
    y = np.linalg.solve(L, delta)
    a = np.linalg.solve(L, basis)
    resid = y-a@np.linalg.lstsq(a,y,rcond=None)[0]
    np.testing.assert_allclose(a.T@resid, 0, atol=1.e-9)
    assert np.linalg.norm(resid)<=np.linalg.norm(y)+1e-10
    return np.linalg.norm(resid)


with open("precision.tsv", "x") as stream:
    out = csv.writer(stream, delimiter="\t", lineterminator="\n")
    out.writerow("interpolation scenario corr_kpc max_gap_kms raw_distance local_distance triplet_distance contrast_dex sigma_dex".split())
    for method in ("linear", "pchip"):
        def interp(v):
            return np.interp(r,rr,v) if method=="linear" else PchipInterpolator(rr,v)(r)
        cases = dict(fields)
        vq = interp(t["ring_Q"])
        fixed = np.sqrt(t["ring_N"]**2+t["smooth_Q"]**2-t["smooth_N"]**2)
        cases["ring_vs_smooth"] = vq, interp(t["smooth_Q"])
        cases["ring_vs_fixed"] = vq, interp(fixed)
        for level in (19, 20, 21):
            d = p[p["level"]==level]
            np.testing.assert_array_equal(d["r"],rr)
            # Numerical error of the paired gap at fixed reference velocity.
            cases[f"gap_error_L{level}"] = vq, vq-interp(d["err_gap"])
        for name, (a, b) in cases.items():
            assert min(a)>0 and min(b)>0
            for length, C in ring_covariances(r,e).items():
                raw = np.linalg.norm(np.linalg.solve(np.linalg.cholesky(C),a-b))
                # Linearized log acceleration errors at the first prediction.
                J = 2/(a*np.log(10))
                cov = J[:,None]*C*J[None,:]
                y = 2*np.log10(a/b)
                local = project(y,cov,X)
                err = np.sqrt(w@cov@w)
                triplet = abs(w@y)/err
                assert triplet <= local+1.e-10
                out.writerow([method,name,length,max(abs(a-b)),raw,local,triplet,w@y,err])
