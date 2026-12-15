import json
import unittest

import numpy as np

from ddo154_angular import apertures,audit


class Angular(unittest.TestCase):
    def sample(self,holes=(),sense=1):
        phi = np.tile(np.arange(64)*np.pi/32,7)
        rings = np.repeat(np.arange(7),64)
        keep = ~np.isin(np.arange(len(phi)),holes)
        phi,rings = phi[keep],rings[keep]
        inc = np.radians(67.9)
        r = 120+30*rings
        x,y = r*np.cos(phi),r*np.sin(phi)*np.cos(inc)
        axis = np.sin(inc)*np.cos(phi)
        selection = apertures(x,y,rings,1.)
        obs = 375+sense*(70*axis+11*np.sin(inc)*np.cos(7*phi)*(rings==3))
        matrix = np.eye(12)[rings+2]*axis[:,None]
        speed = np.full(12,70.)
        speed[5] += 5.
        model = dict(box_kpc=64,mesh=512,model="qumond",pressure=True,stream_kms=speed)
        w = np.diff(np.eye(7),n=2,axis=0)[2:4]
        halo = dict(model,model="halo",stream_kms=np.full(12,70.))
        result = audit(selection,obs,rings,axis,(matrix,None),dict(sense=sense,models=[model,halo]),w)
        json.dumps(result,allow_nan=False)
        return result

    def test_nested_phases(self):
        for sense in (-1,1):
            out = self.sample(sense=sense)
            self.assertEqual(out["status"],"complete")
            np.testing.assert_allclose(out["union"]["observed_kms"],70.)
            for j,row in enumerate(out["phases"]):
                self.assertAlmostEqual(row["systemic_kms"],375.)
                self.assertAlmostEqual(row["observed_kms"][3],70+11*np.cos(j*np.pi/4))
                np.testing.assert_allclose(row["observed_bend_shift_dex"],row["residual_shift_dex"][0],atol=1.e-12)
            self.assertEqual(out["qumond_halo_indices"],[(0,1)])
            self.assertTrue(out["phases"][0]["absolute_residual_order_reversal"][0][0])
            self.assertFalse(out["phases"][4]["absolute_residual_order_reversal"][0][0])
            self.assertTrue(out["phases"][0]["residual_sign_reversal"][0][0])
            self.assertFalse(out["phases"][4]["residual_sign_reversal"][0][0])

    def test_log_mean_and_fit_weights(self):
        out = self.sample()
        summary = out["phase_average"]
        e = 11/70
        exact = np.log10((1-e**2)*(1-e**2/2)**2)/4
        np.testing.assert_allclose(summary["pooled_fit_dex"],0.,atol=1.e-13)
        np.testing.assert_allclose(summary["log_mean_dex"],exact*np.eye(7)[3],atol=1.e-13)
        np.testing.assert_allclose(summary["mean_bend_shift_dex"],[-2*exact,exact],atol=1.e-13)
        from ddo154_angular import phase_average
        w = np.diff(np.eye(7),n=2,axis=0)[2:4]
        out["union"]["observed_kms"][3] *= 1.01
        for phase in out["phases"]:
            phase["observed_bend_shift_dex"] -= 2*np.log10(1.01)*w[:,3]
        changed = phase_average(out,w)
        self.assertAlmostEqual(changed["pooled_fit_dex"][3],-2*np.log10(1.01))
        self.assertEqual(summary["log_mean_dex"],changed["log_mean_dex"])
        self.assertEqual(self.sample(range(7))["phase_average"]["status"],"insufficient_coverage_or_rotation")

    def test_missing_pixels(self):
        out = self.sample([0,65])
        self.assertEqual(out["status"],"partial_coverage")
        self.assertEqual(out["union"]["directions_per_ring"],48)
        self.assertEqual(out["complete_phases"],list(range(2,8)))
        one = self.sample(range(7))
        self.assertNotIn("residual_shift_dex",one["phases"][0])
        self.assertEqual(self.sample(range(8))["status"],"no_complete_phase")


class CommonBias(unittest.TestCase):
    w = np.diff(np.eye(7),axis=0)[:2]

    def test_common_ring_and_duplicate_reductions(self):
        from ddo154_angular import common_bias
        # A single correction must lift both adjacent speed differences.
        # Minimum centred shifts are [-0.1,0,+0.1] dex, twice the separate bound.
        residual = [[[-.2,-.2],[0.,0.]]]
        fit = common_bias(self.w,residual,"qumond")
        self.assertEqual(fit,common_bias(self.w,residual*12,"qumond"))
        self.assertAlmostEqual(fit["fraction"],np.tanh(.05*np.log(10)))
        shift = 2*np.log10(1+np.array(fit["ring_fraction"]))
        np.testing.assert_allclose(self.w@shift,[.1,.1],atol=1.e-12)
        self.assertEqual(common_bias(self.w,residual,"halo")["fraction"],0.)
        opposite = [[[.2,0.],[0.,0.]]]
        conflict = common_bias(self.w,residual+opposite,"qumond")
        self.assertEqual(conflict["status"],"conflicting_bounds")
        np.testing.assert_allclose(conflict["conflict_dex"],[.2,0.])
        self.assertNotIn("fraction",conflict)
        tied = common_bias(self.w,[[[1.,1.],[1.,1.]]],"halo")
        self.assertEqual(tied["status"],"indistinguishable_predictions")
        self.assertEqual(tied["unresolved_model_gaps_by_bend"],[1,1])
        json.dumps(tied,allow_nan=False)

    def test_grid_envelope(self):
        from itertools import product
        from ddo154_angular import shared_comparison
        from ddo154_projection_check import ANCHORS,GRIDS
        models = [dict(box_kpc=b,mesh=m,pressure=p,model=k,
                       bend_residual_dex=[-.2,-.2] if k=="qumond" else [0.,0.])
                  for (b,m),p,k in product(GRIDS,(False,True),("qumond",*ANCHORS))]
        def fit(factor):
            return dict(status="measured",bend_residual_dex=[
                (factor*np.array(m["bend_residual_dex"])).tolist() for m in models])
        order = [{k:m[k] for k in ("box_kpc","mesh","pressure","model")} for m in models]
        files = ["a","b"]
        rows = [dict(file=f,height_kpc=h,pixel_arcsec=s,response=dict(models=models),
                     angular=dict(complete_phases=[0,2],union=fit(1.),model_order=order,
                                  phases=[dict(fit(1.),phase_index=0),dict(fit(1.5),phase_index=2)]))
                for f,h,s in product(files,(.2,.65),(1.5,.75))]
        result = shared_comparison(rows,self.w,files)
        self.assertEqual(len(result),8)
        json.dumps(result,allow_nan=False)
        for entry in result:
            self.assertGreater(entry["including_angular_samples"]["qumond"]["fraction"],
                               entry["all_pixels"]["qumond"]["fraction"])
        rows[0]["angular"]["phases"][0] = dict(status="inconsistent_rotation",phase_index=0)
        self.assertEqual(shared_comparison(rows,self.w,files)[0]["including_angular_samples"]["status"],
                         "insufficient_coverage_or_rotation")
        with self.assertRaises(ValueError):
            shared_comparison(rows[:-1],self.w,files)
        rows[0]["angular"]["model_order"] = order[::-1]
        with self.assertRaisesRegex(ValueError,"response order"):
            shared_comparison(rows,self.w,files)
