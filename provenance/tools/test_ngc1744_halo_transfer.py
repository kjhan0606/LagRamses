import json
import unittest
import numpy as np
from ngc1744_halo_transfer import predictions, decision, audit, halo_parameters, RADII, apertures
from ngc1744_beam_transfer import transfer


class HaloTransferTest(unittest.TestCase):
    def setUp(self):
        self.fit = dict(rotation=dict(status="conditional",joint_strict_limit_kms=.5),
                        triplets_kpc=[RADII[[0,2,4]].tolist()],triplet_weights=[.25],
                        qumond_above_kms=1.)
        self.points = apertures().reshape(-1,2)
        self.flux = np.where(self.points[:,0]>50,2.,1.)
        self.cov = np.diag([100.,180.])
        plane = -(np.indices((64,64))-31.5)*1.e-11
        self.planes = dict(resolved_newton=plane,resolved_qumond=plane*2)
        m,r,c = halo_parameters(1.e9,0.,0.)
        self.report = dict(mesh=64,box_kpc=32.,m200_msun=m,r200_kpc=r,c200=c)

    def samples(self):
        return list(predictions(self.points,self.flux,self.cov,self.planes,"resolved",self.report,1.e9))

    def test_nominal_matches_original_beam(self):
        rows = self.samples()
        self.assertEqual(len(rows),18)
        self.assertTrue(all(los is not None for meta,los in rows))
        ref = next(transfer(self.points,self.flux,self.planes,"resolved",self.report,self.cov))
        meta,los = rows[8]
        self.assertEqual(meta["profile"],"nfw")
        score = decision(self.fit,los)
        self.assertAlmostEqual(score["score_kms"],ref["control_smoothed_los_kms"]*.25)
        self.assertAlmostEqual(score["side_difference_kms"],ref["control_side_difference_kms"])
        self.assertGreater(rows[0][0]["m200_msun"],rows[-1][0]["m200_msun"])
        self.assertGreater(rows[4][0]["c200"],rows[0][0]["c200"])
        self.assertGreater(np.max(abs(rows[9][1]-los)),.01)

    def test_separate_families(self):
        samples = self.samples()
        for _,los in samples:
            los[0] = 20.
            los[1] = -20.
        samples[-1][1][0,2] += 5.
        report = dict(resolved=self.fit,circular=dict(rotation=dict(status="abstain")),scenarios=["s"])
        def result():
            data = audit({("s","resolved"):samples},report)
            json.dumps(data,allow_nan=False)
            return data["resolved"]
        self.assertEqual(result()["nfw"]["joint_strict_limit_kms"],.5)
        self.assertEqual(result()["dc14"]["counts"]["threshold_lost"],1)
        samples[-1] = samples[-1][0],None
        self.assertEqual(result()["dc14"]["counts"]["outside_calibration"],1)
        samples.pop()
        with self.assertRaises(ValueError):
            result()

    def test_missing_rays_and_mass_mismatch(self):
        self.flux[:] = 0
        self.assertEqual(decision(self.fit,self.samples()[0][1])["status"],"missing_or_ambiguous")
        self.report["c200"] *= 2.
        with self.assertRaises(AssertionError):
            self.samples()

    def test_crossed_tracer_failure_despite_separate_passes(self):
        from ngc1744_halo_transfer import cross_tracers
        samples = self.samples()
        for _,los in samples:
            los[0],los[1] = 20.,-20.
        report = dict(resolved=self.fit,circular=dict(rotation=dict(status="abstain")),scenarios=["s"])
        def check():
            return audit({("s","resolved"):samples},report)
        base = check()
        control = dict(resolved=dict(status="preserved",joint_strict_limit_kms=.3,
                       rows=[dict(scenario="s",model="nfw",shift_kms=0.,clearance_kms=1.,
                                  side_difference_kms=40.)]),circular=dict(status="no_oriented_score"))
        self.assertEqual(cross_tracers(base,check(),control)["resolved"]["dc14"]["joint_strict_limit_kms"],.3)
        samples[-1][1][0,2] += 5.
        out = cross_tracers(base,check(),control)["resolved"]
        self.assertTrue(out["rows"][-1]["threshold_crossed"])
        self.assertEqual(out["dc14"],dict(status="abstain"))
        self.assertEqual(out["nfw"]["status"],"preserved")
        json.dumps(out,allow_nan=False)
        samples[8][1][0,2] += .2
        with self.assertRaises(AssertionError):
            cross_tracers(base,check(),control)

    def test_tracer_interval(self):
        from ngc1744_halo_transfer import mixture_bound,mixture_limits
        q = []
        rows = list(predictions(self.points,self.flux,self.cov,self.planes,"resolved",
                                self.report,1.e9,qumond=q))
        ref = next(transfer(self.points,self.flux,self.planes,"resolved",self.report,self.cov))
        self.assertAlmostEqual(decision(self.fit,q[0])["score_kms"],ref["qumond_smoothed_los_kms"]*.25)
        w = np.zeros(len(RADII))
        f = np.log(RADII[2]/RADII[0])/np.log(RADII[4]/RADII[0])
        w[[0,2,4]] = .25*np.array([f-1,1.,-f])
        self.fit["ring_sum_weights"] = w.tolist()
        a = np.ones_like(q[0])*20
        a[1] *= -1
        for _,los in rows:
            los[:] = a
        b = a.copy()
        b[0,2] += 8.
        report = dict(resolved=self.fit,circular=dict(rotation=dict(status="abstain")),scenarios=["s"])
        key = ("s","resolved")
        ok = dict(status="preserved",joint_strict_limit_kms=.5)
        def check(c):
            return mixture_limits({key:rows},{key:rows},{key:(b,c)},report,
                                  dict(resolved=dict(nfw=ok,dc14=ok)))["resolved"]
        self.assertEqual(check(b)["dc14"],ok)
        # A uniform shift leaves either endpoint score unchanged. Unequal
        # beam flux ratios can realize a worse intermediate score.
        c = b+10.
        self.assertAlmostEqual(mixture_bound(self.fit,b,c,1),-4.)
        self.assertEqual(check(c)["nfw"]["status"],"abstain")
        ratio = np.where(w>0,.01,100.)[None,:,None]
        mid = (b+ratio*c)/(1+ratio)
        self.assertLess(decision(self.fit,mid)["score_kms"],1.)
        c[1,0,0] = np.nan
        self.assertIsNone(mixture_bound(self.fit,b,c,1))

    def test_empirical_mixture(self):
        from ngc1744_halo_transfer import mixture_limits
        rays = []
        ref = next(transfer(self.points,self.flux,self.planes,"resolved",self.report,
                            self.cov,empirical=True,scalar_centroids=rays))
        self.assertAlmostEqual(decision(self.fit,rays[0])["score_kms"],
                               ref["empirical_smoothed_los_kms"]*.25)
        r = RADII[[0,2,4]]
        f = np.log(r[1]/r[0])/np.log(r[2]/r[0])
        w = np.zeros(len(RADII))
        w[[0,2,4]] = .25*np.array([f-1,1.,-f])
        self.fit["ring_sum_weights"] = w.tolist()
        key = ("s","resolved")
        report = dict(resolved=self.fit,circular=dict(rotation=dict(status="abstain")),scenarios=["s"])
        a = np.full_like(rays[0],20.)
        a[1] *= -1
        q = a.copy()
        q[0,2] += 8.
        samples = {key:self.samples()}
        for _,los in samples[key]:
            los[:] = a
        ok = dict(status="preserved",joint_strict_limit_kms=.4)
        crossed = dict(resolved=dict(nfw=ok,dc14=ok))
        control = dict(threshold_kms=1.,rows=[dict(scenario="s",oriented_kms=0.)])
        summary = dict(threshold_kms=1.,clipped_control=control,joint_strict_limit_kms=.5,
                       status="separated_from_scalar_and_nominal_nfw")
        def check(b):
            data = mixture_limits(samples,samples,{key:(q,q)},report,crossed,
                empirical=({key:(a,b)},dict(resolved=control),dict(resolved=summary)))
            json.dumps(data,allow_nan=False)
            return data["resolved"]
        self.assertAlmostEqual(check(a)["empirical"]["joint_strict_limit_kms"],.5)
        self.assertAlmostEqual(check(a+1.5)["dc14"]["including_empirical_strict_limit_kms"],.25)
        uncertain = check(a+10.)
        self.assertEqual(uncertain["empirical"]["status"],"abstain")
        self.assertNotIn("including_empirical_strict_limit_kms",uncertain["nfw"])
        self.assertEqual(uncertain["nfw"]["status"],"preserved")
        with self.assertRaises(AssertionError):
            check(q)
        summary["threshold_kms"] = 2.
        with self.assertRaisesRegex(ValueError,"threshold"):
            check(a)
