"""Split the initial gas specific angular momentum into cell and subcell terms."""
import json
from pathlib import Path

import numpy as np

from qumond_peak_zoom_registration import FIELDS, cube
from ramses_snapshot_units import CRITICAL_DENSITY_H1


def moment(m, x, v):
    centre = np.average(x, axis=0, weights=m)
    bulk = np.average(v, axis=0, weights=m)
    return np.average(np.cross(x-centre, v-bulk), axis=0, weights=m)


def split(root, level, radius, model, metadata, ref):
    folder = root/model/"ics"/f"level_{level:03d}"
    n = 2**(level-8)
    sub = n//4
    mask, h = cube(folder/"ic_refmap")
    xyz = (np.array(metadata["original_xyz"])+metadata["shift_xyz"]) % 256
    start = xyz*n - np.rint(np.array(h[4:7])/h[3]).astype(int)
    parent = np.indices((2*radius+1,)*3).reshape(3,-1).T-radius
    parent = parent[(parent**2).sum(axis=1)<=radius**2]
    coarse = (parent[:,None,:]*4+np.indices((4,)*3).reshape(3,-1).T).reshape(-1,3)
    index = coarse[:,None,:]*sub + np.indices((sub,)*3).reshape(3,-1).T
    sel = tuple(np.moveaxis(index+start, -1, 0))
    for ix, size in zip(sel, mask.shape[::-1]):
        assert ix.min()>=0 and ix.max()<size
    assert np.all(mask.T[sel]==1)
    gas = np.empty((*index.shape[:2],4))
    for k, field in enumerate(FIELDS):
        val, head = cube(folder/field)
        assert head == h
        gas[:,:,k] = val.T[sel]
    m = 1+gas[:,:,0]
    assert np.all(m>0)
    v = gas[:,:,1:]
    x = (index+.5-n/2)*(h[3]*h[7]*1000)
    mass = m.sum(axis=1)
    def mean(a):
        return np.einsum("ij,ijk->ik",m,a)/mass[:,None]
    pos, vel = mean(x), mean(v)
    orbit = moment(mass,pos,vel)
    internal = mean(np.cross(x-pos[:,None,:],v-vel[:,None,:]))
    inside = np.average(internal,axis=0,weights=mass)
    direct = moment(m.ravel(),x.reshape(-1,3),v.reshape(-1,3))
    np.testing.assert_allclose(orbit+inside,direct,atol=1e-13,rtol=1e-10)
    msun = mass.sum()*CRITICAL_DENSITY_H1*(h[10]/100)**2*h[11]*h[3]**3
    np.testing.assert_allclose(msun,ref["mass_msun"],atol=0,rtol=1e-12)
    if root.name == "zoom":
        np.testing.assert_allclose(direct,ref["j_kpc_kms"],atol=1e-13,rtol=1e-10)
    else:
        raw = np.cross(pos,vel)
        independent = np.average(raw,axis=0,weights=mass)-np.cross(
            np.average(pos,axis=0,weights=mass),np.average(vel,axis=0,weights=mass))
        np.testing.assert_allclose(independent,direct,atol=1e-13,rtol=1e-10)
    if sub == 1:
        np.testing.assert_allclose(inside,0,atol=1e-24)
    density = mass/sub**3
    return dict(j=direct.tolist(), orbital=orbit.tolist(), internal=inside.tolist(),
                mean_local_norm=float(np.average(np.linalg.norm(internal,axis=1),weights=mass)),
                norm=float(np.linalg.norm(direct))), (density,vel)


def main():
    reports = {}
    for key in ["zoom","shallow"]:
        meta = json.loads(Path(key,"summary.json").read_text())
        assert meta["site"] == "l_PP"
        refs = json.loads(Path(key+".json").read_text())
        reports[key] = (meta,{(x["model"],x["radius"],x["level"]):x for x in refs})
    assert reports["zoom"][0]["original_xyz"] == reports["shallow"][0]["original_xyz"]
    out = []
    for model in "ql":
        for radius in [2,4]:
            row = dict(model=model,radius=radius)
            for key,level,label in [("shallow",10,"old"),("zoom",10,"nested"),("zoom",13,"fine")]:
                meta,refs = reports[key]
                data,(rho,vel) = split(Path(key),level,radius,model,meta,refs[model,radius,level])
                if label == "old":
                    rho0,vel0 = rho,vel
                else:
                    data["rms_delta_change"] = float(np.mean((rho-rho0)**2)**.5)
                    data["rms_velocity_change_kms"] = float(np.mean(((vel-vel0)**2).sum(axis=1))**.5)
                row[label] = data
            out.append(row)
    print(json.dumps(out,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
