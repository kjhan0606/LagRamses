"""Analytic rotation and independent full-reader tests."""
import unittest
import sys
from pathlib import Path
import json

import h5py
import numpy as np
from scipy.sparse.csgraph import connected_components

from zoom_stellar_groups import groups, measure, stellar_kinematics
from ramses_snapshot_units import physical_units


class RotationTests(unittest.TestCase):
    def test_tilted_periodic_counterrotating_disc(self):
        t=np.arange(16)*np.pi/8
        rr=np.column_stack([np.cos(t),np.sin(t),0*t])
        vv=np.cross([0.,0.,1.],rr)*50
        a=np.pi/5
        rotation=np.array([[1,0,0],[0,np.cos(a),-np.sin(a)],[0,np.sin(a),np.cos(a)]])
        pos=(np.tile(rr@rotation.T,(2,1))/100 + [.999,.001,.995])%1
        vel=np.vstack((vv,-vv))@rotation.T + [123.,-42.,56.]
        mass=np.repeat([3.,1.],16)
        group,=groups(pos,mass,np.arange(1,33),100.,.45,2,vel)
        got=group["kinematics"]
        np.testing.assert_allclose(got["spin_axis"],rotation[:,2],atol=1e-12)
        np.testing.assert_allclose([got["kappa_co"],got["specific_j_kpc_kms"],got["rms_speed_kms"]],
                                   [.75,25.,50.],atol=1e-12)

    def test_degenerate_axis(self):
        r=np.array([[1.,0,0],[-1.,0,0],[0,1.,0],[0,-1.,0]])
        for v in (r, 0*r, np.vstack(([0,1.,0],[0,-1.,0],[1.,0,0],[-1.,0,0]))):
            result=stellar_kinematics(r,v,np.ones(4))
            self.assertIsNone(result["spin_axis"])
            self.assertIsNone(result["kappa_co"])


def verify_native(path):
    # Independent brute-force reference. This small saved fixture includes
    # live stars, CDM and cloud particles. Never use this O(N^2) path on a zoom.
    with h5py.File(path) as f:
        p=f["particles"]
        sel=(p["ptypep"][:]==1)&(p["mass"][:]>0)
        assert 2 < sel.sum() <= 115 and len(sel)==3184
        pos=np.stack([p[f"x_{i}"][:][sel] for i in (1,2,3)],axis=1)
        vel=np.stack([p[f"v_{i}"][:][sel] for i in (1,2,3)],axis=1)
        mass=p["mass"][:][sel]
        ids=p["identity"][:][sel]
        units=physical_units(path,*(np.asarray(f["header"].attrs[k]).item()
                                  for k in ("aexp","boxlen_ini","h0","omega_m")))
    dist=pos[:,None]-pos
    norms=np.linalg.norm(dist-np.rint(dist),axis=2)*units.box_kpc
    link=20.
    _, labels=connected_components(norms<=link,directed=False)
    rows=measure(path,link,2,kinematics=True)
    checked=[]
    for obj in rows["groups"]:
        ix=labels==labels[np.flatnonzero(ids==obj["first_star_id"])[0]]
        assert ix.sum()==obj["stars"]
        r=pos[ix]-pos[ix][0]
        r-=np.rint(r)
        assert np.all(np.ptp(r,axis=0)<.5)
        r-=np.average(r,axis=0,weights=mass[ix])
        v=vel[ix]-np.average(vel[ix],axis=0,weights=mass[ix])
        ell=np.cross(r,v)
        j=np.average(ell,axis=0,weights=mass[ix])
        norm=np.linalg.norm(j)
        if not norm:
            continue
        axis=j/norm
        cyl=np.linalg.norm(r-np.outer(r@axis,axis),axis=1)
        keep=(ell@axis>0)&(cyl>0)
        corot=np.sum(mass[ix][keep]*((ell[keep]@axis)/cyl[keep])**2)
        kinetic=np.sum(mass[ix]*np.sum(v*v,axis=1))
        # Independent km/s conversion from the native ASCII units.
        meta=dict(line.split("=",1) for line in path.with_name("info_00001.txt").read_text().splitlines() if "=" in line)
        meta={k.strip():v.strip() for k,v in meta.items()}
        speed_unit=float(meta["unit_l"])/float(meta["unit_t"])/1e5
        ref=[corot/kinetic,norm*units.box_kpc*speed_unit]
        got=obj["kinematics"]
        np.testing.assert_allclose([got["kappa_co"],got["specific_j_kpc_kms"]],ref,rtol=3e-9,atol=1e-12)
        checked.append(obj)
    assert checked
    return dict(link_proper_kpc=link,positive_mass_stars=int(sel.sum()),tested_groups=checked)


if __name__=="__main__":
    print(json.dumps(verify_native(Path(sys.argv[1])),indent=2,allow_nan=False))
