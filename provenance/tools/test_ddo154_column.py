import unittest
from unittest.mock import patch
import numpy as np

from ddo154_column import distances, halo_v2, radial_v2, speeds
from ddo154_vertical import quadrature
from ngc2403_fr02_periodic_boxes import KPC_CM, ring_speeds


class RadialTest(unittest.TestCase):
    def test_vertical_variation(self):
        cell = .1
        x = (np.arange(48)+.5)*cell
        r = np.array([.7,1.1,2.2])
        z,w = quadrature(.2,cell)
        phi = .5*(x[:,None,None]**2+x[None,:,None]**2)*(1+x**2)
        fields = radial_v2(phi,r,z,cell,2.)
        expected = 4*r[:,None]**2*np.interp(z,x,1+x*x)
        np.testing.assert_allclose(fields[2],expected,rtol=1.e-12)
        v = speeds(fields,z,w,.2)
        np.testing.assert_allclose(v["midplane_mean"],2*r*np.sqrt(1+x[0]**2))
        np.testing.assert_allclose(v["column_16h"],2*r*np.sqrt(1+2*.2**2),rtol=.002)
        self.assertTrue(np.all(v["column_16h"]>v["column_12h"]))

    def test_same_as_full_mirrored_plane(self):
        x = np.arange(36)+.5
        phi = (x[:,None,None]**4+1.8*x[None,:,None]**2+x**2)
        r = np.array([.75,4.,7.3,8.2])
        median,mean,_ = radial_v2(phi,r,np.array([0.,.4]),1.,1.)
        speed = ring_speeds(phi,r,KPC_CM,KPC_CM/1.e5,dx=1.)
        np.testing.assert_allclose(median,speed**2,rtol=1.e-12)
        self.assertGreater(np.max(abs(median-mean)),1.)

    def test_projection(self):
        with patch("ddo154_column.dm_v2",return_value=25.):
            halo = dict(dmo_m200c_msun=1.,r200c_kpc=2.,c200c=4.)
            np.testing.assert_allclose(halo_v2(np.array([3.]),np.array([0.,4.]),halo),[[25.,9.]])

    def test_free_speed_scale(self):
        v = np.array([20.,30.,40.])
        cov = np.eye(3)+.2
        obs = dict(speed_kms=2*v,cov_dex2={"test":cov})
        self.assertAlmostEqual(distances(v,obs)["test"],0.)
        obs["speed_kms"][1] *= 10.
        self.assertAlmostEqual(distances(v,obs)["test"],np.sqrt(8/3))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            radial_v2(np.zeros((8,8,8)),np.array([1.]),np.array([6.]),1.,1.)


class PressureTest(unittest.TestCase):
    def test_known_squared_speed_crossing(self):
        from ddo154_column import pressure_path
        n = np.ones(3)
        q = np.array([2.,1.,1.])
        for first,last,expected in ((n,q,1/3),(q,n,2/3)):
            row = pressure_path(q,n,first,last,np.eye(3))
            self.assertEqual(row["status"],"unique_crossing")
            self.assertAlmostEqual(row["pressure_fraction"],expected)
            self.assertAlmostEqual(sum(row["centered_ring_terms"]),row["circular_gap2"]-row["rotation_gap2"])
        self.assertEqual(pressure_path(q,n,n,[1.1,1.,1.],np.eye(3))["status"],"no_crossing")
        self.assertEqual(pressure_path(q,n,n,np.sqrt(q),np.eye(3))["status"],"endpoint_near_tie")

    def test_rescaling_and_degenerate_models(self):
        from ddo154_column import pressure_path
        x = np.arange(1.,5.)
        cov = np.eye(4)+.1
        row = pressure_path(x,x[::-1],x,2*x,cov)
        self.assertAlmostEqual(row["rotation_gap2"],row["circular_gap2"])
        np.testing.assert_allclose(row["centered_ring_terms"],0.,atol=1.e-12)
        self.assertIsNone(row["pressure_fraction"])
        self.assertEqual(pressure_path(x,2*x,x,x[::-1],cov)["status"],"endpoint_near_tie")
        with self.assertRaises(ValueError):
            pressure_path(x,x,x,x,np.triu(cov))

    def test_marginal_scores(self):
        import json
        from ddo154_column import influence
        r = np.arange(1.,8.)
        cov = np.exp(-abs(r[:,None]-r[None,:]))*np.outer(r,r)*.001
        vr = 10+r**.5
        vc = vr+.02*r**2
        obs = {key:dict(speed_kms=v.tolist(),cov_dex2={"exp":cov.tolist()})
               for key,v in (("rotation_fixed_cov",vr),("circular",vc))}
        q,n = vc*1.2,vr*.8
        models = {key:{"plane":dict(speed_kms=v.tolist(),shape_distance={
            k:distances(v,o) for k,o in obs.items()})} for key,v in (("qumond",q),("halo",n))}
        row, = influence(r,models,obs)
        json.dumps(row,allow_nan=False)
        self.assertEqual(len(row["leave_one_out"]),7)
        for i,sub in enumerate(row["leave_one_out"]):
            keep = np.arange(7)!=i
            self.assertEqual(sub["omitted_kpc"],r[i])
            for v,key in ((vr,"rotation_gap2"),(vc,"circular_gap2")):
                case = dict(speed_kms=v[keep],cov_dex2={"exp":cov[np.ix_(keep,keep)]})
                dn,dq = [distances(model[keep],case)["exp"] for model in (n,q)]
                self.assertAlmostEqual(sub[key],dn**2-dq**2)
        obs["circular"]["cov_dex2"]["exp"][0][0] *= 2
        with self.assertRaises(ValueError):
            influence(r,models,obs)
