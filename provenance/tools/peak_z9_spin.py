"""Measure rotation and radial motion in the same coarse gas apertures."""
import json
from pathlib import Path
import sys

import numpy as np

from peak_z9_flow import N, moment, read_mesh, read_rows
from peak_z9_peaks import EPOCH, SHIFTS, masks, rates, sphere
from ramses_snapshot_units import physical_units


def decompose(m, x, v, h):
    """Use proper separations in Mpc and velocities in km/s, relative to the mass centre."""
    w = m / m.sum()
    r = x - w @ x
    u = v - w @ v
    p = u + h*r
    j = w @ np.cross(r, p)
    norm = np.linalg.norm(j)
    np.testing.assert_allclose(j, w @ np.cross(r, u), atol=1.e-10, rtol=1.e-11)
    r2 = np.sum(r*r, axis=1)
    s = np.sum(r*p, axis=1)
    radial2 = np.divide(s*s, r2, out=np.zeros_like(s), where=r2>0)
    k = w @ np.sum(p*p, axis=1)
    assert k>0
    radial = (w @ radial2)/k
    inward = (w @ (radial2*(s<0)))/k
    rate = (w @ s) / (w @ r2)
    homologous = rate**2 * (w @ r2) / k
    assert 0 <= homologous <= radial+1.e-11 and radial <= 1+1.e-11
    result = dict(mass_cells=m.sum(), specific_j_kpc_kms=1000*norm, rms_kms=np.sqrt(k),
                  C=1-rate/h, radial=radial, inward=inward, homologous=homologous)
    if norm <= 1.e-12*np.sqrt(k*(w @ r2)):
        return dict(**result, axis=None)
    axis = j/norm
    tangent = np.cross(axis,r)
    R = np.linalg.norm(tangent, axis=1)
    ell = (tangent*p).sum(axis=1)
    vt = np.divide(ell, R, out=np.zeros_like(ell), where=R>0)
    co = (w @ np.maximum(vt,0)**2)/k
    az = (w @ (vt*vt))/k
    solid = norm**2/(w @ (R*R))/k
    np.testing.assert_allclose(w @ ell, norm, rtol=1.e-10, atol=1.e-12)
    assert 0 <= solid <= co+1.e-11 and co <= az+1.e-11 and radial+az <= 1+1.e-11
    return dict(**result, axis=axis.tolist(), azimuthal=az, corotating=co, rigid=solid)


def tests():
    r = sphere(2).astype(float)
    h = 2.
    m = np.ones(len(r))
    for sign in (1,-1):
        v = np.cross([0.,0.,sign*5.], r) - h*r + [5.,4.,3.]
        d = decompose(m,r,v,h)
        np.testing.assert_allclose(d["axis"],[0,0,sign],atol=1.e-14)
        np.testing.assert_allclose([d[k] for k in ("rigid","corotating","azimuthal","C","radial")],
                                   [1,1,1,1,0],atol=1.e-14)
    d = decompose(m,r,-2*h*r,h)
    assert d["axis"] is None
    np.testing.assert_allclose([d[k] for k in ("inward","radial","homologous","C")],[1,1,1,2])
    d = decompose(m,r,np.zeros_like(r),h)
    np.testing.assert_allclose([d["radial"],d["inward"],d["C"]],[1,0,0],atol=1.e-14)
    # Equal lever arms with three times more mass rotating in one sense.
    r = np.array([[1.,0.,0.],[-1.,0.,0.],[0.,1.,0.],[0.,-1.,0.]])
    v = np.cross([0.,0.,1.],r)
    v[2:] *= -1
    d = decompose(np.array([3.,3.,1.,1.]),r,v-h*r,h)
    np.testing.assert_allclose([d["azimuthal"],d["corotating"],d["rigid"]],[1,.75,.25])


def measure(cube, meta, pos, radius):
    dx = sphere(radius)
    pts = np.vstack([pos,pos+SHIFTS])
    gas = cube[tuple(((pts[:,None,:]+dx)%N).transpose(2,0,1))]
    m,v = gas[...,0],gas[...,1:4]
    x,h = dx*meta["proper_cell_mpc"],meta["hubble_kms_mpc"]
    variants = [decompose(a,x,b,h) for a,b in zip(m,v)]
    cut = m[0].copy()
    cut[cut.argmax()] = 0
    variants.append(decompose(cut,x,v[0],h))
    d = variants[0]
    np.testing.assert_allclose([a["C"] for a in variants[:7]],moment(m,v,x,h),atol=1.e-12)
    d["principal_max"] = rates(m[:1],v[:1],x,h)[0,-1]
    d["mass_msun"] = meta["cell_msun"]*m[0].sum()
    for name in ("radial","inward","azimuthal","corotating","rigid"):
        values = [a[name] for a in variants]
        d[name+"_range"] = [min(values),max(values)]
    return d


def run(root):
    cube, meta = read_mesh(root,EPOCH)
    saved = json.loads(Path(root,"summary.json").read_text())["saved"]
    units = physical_units(Path(root,"output_00001/data_00001.h5"),saved["aexp"],
                           saved["boxlen_ini"],saved["h0"],saved["omega_m"])
    meta["cell_msun"] = units.mass_msun*saved["gas_mass_code"]/N**3
    assert 1.e9 < meta["cell_msun"] < 1.4e9
    data = np.load("catalogue.npz",allow_pickle=False)
    t = data["q_at_q"]
    np.testing.assert_array_equal(data["q_xyz"], np.load("reference.npz",allow_pickle=False)["q_xyz"])
    np.testing.assert_allclose(t, np.load("reference.npz",allow_pickle=False)["q_at_q"],atol=1.e-11)
    ids = np.flatnonzero(masks(t)["stable_core_three_axes"])
    assert len(ids)==4
    reference = data["q_at_"+root]
    points = {str(i+1):p for i,p in enumerate(data["q_xyz"])}
    for pilot in read_rows("pilot.tsv"):
        points[pilot["sample_signs"]] = np.array([int(pilot["i"+k]) for k in "xyz"])
    entries = {}
    for name,p in points.items():
        a,b = [measure(cube,meta,p,r) for r in (2,4)]
        if name.isdigit():
            for row,ref in zip((a,b),reference[:,int(name)-1]):
                np.testing.assert_allclose([row["C"],row["principal_max"]],ref[[1,4]],atol=1.e-10)
        entries[name] = dict(xyz=p.tolist(),inner=a,outer=b,
                             cosine=float(np.dot(a["axis"],b["axis"])))
    assert len(entries)==62
    return dict(meta=meta,model=root,selected=[str(i+1) for i in ids],sites=entries)


if __name__=="__main__":
    tests()
    print(json.dumps(run(sys.argv[1]),indent=2,allow_nan=False))
