"""Exercise locked projection with actual beam integration on a synthetic disc."""
import json
import unittest
from copy import deepcopy
import numpy as np

from test_zoom_pair_power import many,noise,forecast
from test_zoom_pilot import plan
from rar_zoom_beam import measure,beam_coverage
from rar_zoom_pair_power import gravity_only
from rar_zoom_quadrature import compare
from ramses_snapshot_units import M_PER_KPC


def disc(k):
    data = many()
    r = np.linspace(1.,13.,12*k+1)
    phi = np.arange(8*k)*np.pi/(4*k)
    z = np.linspace(-.1,.1,2*k+1)
    view = dict(indices=[3*k,6*k,9*k],inclination_deg=45.,systemic_kms=[0.]*3,
                azimuths=len(phi),beam_cov_kpc2=[[.0225,0.],[0.,.0225]],heights_kpc=z.tolist())
    covered, stages = {},{}
    for key,levels in (("beam",None),("slab",z)):
        covered[key] = beam_coverage(r,view,levels).tolist()
        shape = (() if levels is None else (len(z),))+(len(r),len(phi))
        rho = np.ones(shape)
        los = 60*np.cos(phi)*np.sin(np.pi/4)*rho
        h = 60**2*1.e6*rho/(r[:,None]*M_PER_KPC)
        q = h*10**(.05*np.log10(r[:,None])**2)
        stages[key] = measure(r,phi,view,rho,los,np.zeros(shape+(2,),int),
                              dict(halo=h,native=h,qumond=q),heights=levels)
    for case in data["cases"].values():
        case.update(azimuths_rad=phi.tolist(),radii_kpc=r.tolist())
        for key,field in case["fields"].items():
            g = (q if key=="qumond" else h)[0]
            if key=="baryon":
                g = np.full_like(g,1.e-11)
            field.update(inward_m_s2=g.tolist(),median_m_s2=g[:,0].tolist())
    data["native"].update(inward_m_s2=h[0].tolist(),median_m_s2=h[0,:,0].tolist())
    data["projection_plan"] = dict(view=view,covered_indices=covered)
    data["native"]["octants"] = dict(view=view)
    data["octants"] = dict.fromkeys(data["cases"],stages)
    return data


class Quadrature(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a,cls.b = disc(1),disc(2)
        p,n = plan(cls.a),noise(cls.a)
        lock = forecast(gravity_only(cls.a),n,.03,pilot=p)["force_sha256"]
        cls.fit = forecast(cls.a,n,.03,pilot=p,force_lock=lock)

    def test_same_disc(self):
        result = compare(self.a,self.b,self.fit)
        json.dumps(result,allow_nan=False)
        for key in ("radial_factor","angular_factor","height_factor"):
            self.assertEqual(result[key],2)
        self.assertEqual(len(result["rows"]),9)
        for row in result["rows"]:
            shape = row["qumond_minus"]["gas"]["scores"]["shape"]
            self.assertGreaterEqual(shape["absolute_weighted_change"]+1.e-12,abs(shape["change"]))
            if row["stage"]=="point":
                self.assertAlmostEqual(shape["change"],0.)
            else:
                self.assertGreater(shape["absolute_weighted_change"],1.e-7)

    def test_no_reselection_or_geometry_drift(self):
        b = deepcopy(self.b)
        b["octants"]["base"]["beam"]["first_harmonic"]["all_angles"]["convolved_kms"]["gas"][6] = None
        row = compare(self.a,b,self.fit)["rows"][1]
        self.assertIsNone(row["qumond_minus"]["gas"])
        self.assertIsNotNone(row["qumond_minus"]["halo"])
        b["native"]["inward_m_s2"][4][2] *= 1.01
        with self.assertRaisesRegex(ValueError,"Gravity changed"):
            compare(self.a,b,self.fit)
        b["projection_plan"]["view"]["inclination_deg"] = 42.
        with self.assertRaisesRegex(ValueError,"geometry"):
            compare(self.a,b,self.fit)
        with self.assertRaisesRegex(ValueError,"finer"):
            compare(self.a,self.a,self.fit)
        with self.assertRaisesRegex(ValueError,"verified"):
            compare(self.a,self.b,{})
