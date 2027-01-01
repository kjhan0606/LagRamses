"""Analytic rotation and independent full-reader tests."""
import shutil
import tempfile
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
        np.testing.assert_allclose(got["bulk_velocity_kms"], [123.,-42.,56.], atol=1e-12)
        np.testing.assert_allclose(got["spin_axis"],rotation[:,2],atol=1e-12)
        np.testing.assert_allclose([got["kappa_co"],got["specific_j_kpc_kms"],got["rms_speed_kms"]],
                                   [.75,25.,50.],atol=1e-12)
        self.assertAlmostEqual(got["effective_stellar_count"], 25.6)
        self.assertEqual(got["leave_one_out_spin"]["defined_axes"], len(mass))
        self.assertAlmostEqual(got["leave_one_out_spin"]["maximum_axis_change_deg"], 0.)

    def test_omission_recomputes_centre_and_bulk_velocity(self):
        positions = np.array([[2., 1., 0.], [-1., 2., .5], [0., -1., 1.], [-3., 1., 1.]])
        velocities = np.array([[-1., 8., 5.], [1., -2., 3.], [4., 5., 1.], [7., 4., -2.]])
        masses = np.array([8., 4., 2., 1.])
        centred = positions - np.average(positions, weights=masses, axis=0)
        report = stellar_kinematics(centred, velocities, masses)

        def direct_direction(indices):
            weights = masses[indices]
            x, v = positions[indices], velocities[indices]
            x -= np.average(x, weights=weights, axis=0)
            v -= np.average(v, weights=weights, axis=0)
            angular_momentum = np.average(np.cross(x, v), weights=weights, axis=0)
            return angular_momentum / np.linalg.norm(angular_momentum)

        whole = direct_direction(np.arange(len(masses)))
        others = np.array([direct_direction(np.flatnonzero(np.arange(len(masses)) != i))
                           for i in range(len(masses))])
        max_angle = np.degrees(np.arccos(np.clip(others @ whole, -1., 1.))).max()
        np.testing.assert_allclose(report["spin_axis"], whole)
        self.assertEqual(report["leave_one_out_spin"]["defined_axes"], len(masses))
        self.assertAlmostEqual(report["leave_one_out_spin"]["maximum_axis_change_deg"], max_angle)

    def test_two_particle_rotation_does_not_define_reduced_axes(self):
        report = stellar_kinematics(np.array([[-2., 0., 0.], [1., 0., 0.]]),
                                    np.array([[0., -2., 0.], [0., 1., 0.]]),
                                    np.array([1., 2.]))
        self.assertEqual(report["kappa_co"], 1.)
        self.assertEqual(report["leave_one_out_spin"],
                         dict(defined_axes=0, undefined_axes=2, maximum_axis_change_deg=None))

    def test_two_unequal_masses_cannot_leave_a_spin_axis(self):
        mass = np.array([1., 1.e-6])
        pos = np.array([[-.1, 0., 0.], [.1, 0., 0.]])
        pos -= np.average(pos, axis=0, weights=mass)
        vel = np.array([[0., -5., 0.], [0., 5., 0.]])
        for order in (slice(None), slice(None, None, -1)):
            report = stellar_kinematics(pos[order], vel[order], mass[order])
            np.testing.assert_allclose(report["spin_axis"], [0., 0., 1.])
            self.assertEqual(report["leave_one_out_spin"],
                             dict(defined_axes=0, undefined_axes=2, maximum_axis_change_deg=None))

    def test_degenerate_axis(self):
        r=np.array([[1.,0,0],[-1.,0,0],[0,1.,0],[0,-1.,0]])
        for v in (r, 0*r, np.vstack(([0,1.,0],[0,-1.,0],[1.,0,0],[-1.,0,0]))):
            result=stellar_kinematics(r,v,np.ones(4))
            self.assertIsNone(result["spin_axis"])
            self.assertIsNone(result["kappa_co"])
            self.assertIsNone(result["leave_one_out_spin"])


def verify_native(path, link):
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
    _, labels=connected_components(norms<=link,directed=False)
    rows=measure(path,link,2,kinematics=True)
    checked=[]
    undefined=0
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
        scale=np.average(np.linalg.norm(r,axis=1)*np.linalg.norm(v,axis=1),weights=mass[ix])
        if norm<=64*np.finfo(float).eps*scale or np.all(vel[ix]==vel[ix][0]):
            assert obj["kinematics"]["kappa_co"] is None
            undefined+=1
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
        np.testing.assert_allclose(got["bulk_velocity_kms"], np.average(vel[ix],axis=0,weights=mass[ix])*speed_unit,
                                   rtol=3e-9,atol=1e-12)
        checked.append(obj)
    assert len(rows["groups"])==sum(np.count_nonzero(labels==i)>=2 for i in np.unique(labels))
    return dict(link_proper_kpc=link,positive_mass_stars=int(sel.sum()),groups=len(rows["groups"]),
                undefined_axes=undefined,tested_groups=checked)


if __name__=="__main__":
    original=Path(sys.argv[1])
    result={"native":[verify_native(original,link) for link in (20.,50.)]}
    # Independently exercise physical units and nonzero velocities through the
    # native layout, even when the real fixture contains co-located stellar births.
    with tempfile.TemporaryDirectory(dir=".") as directory:
        fixture=Path(directory)/original.name
        shutil.copyfile(original,fixture)
        shutil.copyfile(original.with_name("info_00001.txt"),fixture.with_name("info_00001.txt"))
        with h5py.File(fixture,"r+") as f:
            stars=np.flatnonzero((f["particles/ptypep"][:]==1)&(f["particles/mass"][:]>0))
            angle=np.arange(len(stars))*2*np.pi/len(stars)
            radius=.004
            for i,x in enumerate((.999+radius*np.cos(angle),.5+radius*np.sin(angle),np.full_like(angle,.5)),1):
                f[f"particles/x_{i}"][stars]=x%1.
            for i,v in enumerate((-.02*np.sin(angle),.02*np.cos(angle),np.zeros_like(angle)),1):
                f[f"particles/v_{i}"][stars]=v
        ring=verify_native(fixture,20.)
        group,=ring["tested_groups"]
        assert group["stars"]==len(stars)
        np.testing.assert_allclose(group["kinematics"]["kappa_co"],1.,atol=1e-12)
        result["injected_rigid_rotation"]=ring
    print(json.dumps(result,indent=2,allow_nan=False))
