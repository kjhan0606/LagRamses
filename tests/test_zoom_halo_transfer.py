"""Synthetic fixed-source transfer and independent Newtonian reconstruction."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"provenance/tools"))
from rar_zoom_halo_transfer import halo_field, prepare, transfer
from rar_zoom_source import forces


def fixture():
    r = [1.,2.,3.,4.,5.,6.]
    phi = (np.arange(4)*np.pi/2).tolist()
    b = np.tile([1.,1.,1.,5.],(6,1))*1.e-10
    q = np.full_like(b,2.e-10)
    q[4] *= 1.1
    plan = dict(radii_kpc=r,azimuths_rad=phi,scale_factor=1.,azimuth_shifts=[0,1],
                donor_ids=["sim"],tolerance_dex=.001,minimum_spacing_kpc=.5,
                log10_acceleration_covariance_dex2=(1.e-6*np.eye(6)).tolist(),
                a0_m_s2=1.2e-10,error_multiplier=1.,
                cases=dict(base=dict(baryon_m_s2=b.tolist(),qumond_m_s2=q.tolist())))
    donor = dict(radii_kpc=r,azimuths_rad=phi,source=dict(dark_component="cdm",wave=None,
                 scale_factor=1.,mass_msun=dict(cdm=1.),snapshot="synthetic"),
                 disc_normal=[0,0,1],major=[1,0,0],fields={})
    gas = 3*b
    dm = np.tile([0.,0.,4.,0.],(6,1))*1.e-10
    for name,a in (("baryon",gas),("halo",gas+dm)):
        donor["fields"][name] = dict(inward_m_s2=a.tolist(),median_m_s2=np.median(a,axis=1).tolist())
    return plan,donor


class HaloTransfer(unittest.TestCase):
    def test_rotate_before_median(self):
        plan,donor = fixture()
        _,lock = prepare(plan)
        report = transfer(plan,lock,{"sim":donor})
        json.dumps(report,allow_nan=False)
        models = report["family"]["models"]
        np.testing.assert_allclose(models["sim@0"]["base"],3.e-10,atol=0)
        np.testing.assert_allclose(models["sim@1"]["base"],1.e-10,atol=0)
        # Median unchanged, angular structure changed.
        plan["cases"]["base"]["baryon_m_s2"][0].reverse()
        with self.assertRaisesRegex(ValueError,"plan"):
            transfer(plan,lock,{"sim":donor})

    def test_missing_or_wrong_donor(self):
        plan,donor = fixture()
        _,lock = prepare(plan)
        with self.assertRaisesRegex(ValueError,"family"):
            transfer(plan,lock,{})
        donor["source"]["scale_factor"] = .5
        with self.assertRaisesRegex(ValueError,"epoch"):
            transfer(plan,lock,{"sim":donor})
        donor["source"]["scale_factor"] = 1.
        donor["source"]["dark_component"] = "fdm"
        with self.assertRaisesRegex(ValueError,"CDM"):
            transfer(plan,lock,{"sim":donor})

    def test_direct_poisson_with_changed_stars(self):
        plan,_ = fixture()
        n = 32
        x,y,z = np.indices((n,)*3)-16
        dark = 1.e6*np.exp(-((x-2.)**2+2*y*y+z*z)/25.)
        stars = 1.e7*np.exp(-(x*x+y*y+5*z*z)/40.)
        target = 1.e7*np.exp(-((y-1.)**2+2*x*x+5*z*z)/30.)
        meta = dict(mesh=n,cell_kpc=.5,center_grid=[16.]*3,scale_factor=1.,
                    wave=None,dark_component="cdm",mass_msun=dict(cdm=dark.sum()),snapshot="synthetic")
        def solve(source):
            return forces(source,dark,meta,plan["radii_kpc"],[0,0,1],[1,0,0],4)
        donor = solve(stars)
        direct = solve(target)["fields"]
        predicted = np.asarray(direct["baryon"]["inward_m_s2"])+halo_field(donor,plan)
        np.testing.assert_allclose(predicted,direct["halo"]["inward_m_s2"],rtol=1.e-11,atol=1.e-24)
