import unittest
import numpy as np
from ngc1744_sky_margin import margin


class MarginTest(unittest.TestCase):
    def test_paired_gap_is_insufficient(self):
        # Both paired gaps are positive. No single threshold works.
        fit = margin([[1],[3]],[[0],[2]],[[1,-.5,-.5]])
        self.assertEqual(fit["status"],"abstain")
        self.assertAlmostEqual(fit["gap_upper_kms"],0)

    def test_single_triplet(self):
        for sign in (1,-1):
            fit = margin([[sign*4],[sign*7]],[[0],[sign*2]],[[1,-.5,-.5]])
            self.assertEqual(fit["status"],"separated")
            self.assertAlmostEqual(fit["gap_lower_kms"],.5)
            self.assertAlmostEqual(fit["gap_upper_kms"],.5)
            self.assertAlmostEqual(fit["strict_per_sample_limit_kms"],.25)
            self.assertAlmostEqual(fit["qumond_above_kms"],.75)

    def test_shared_rings(self):
        # Two triplets each touch zero but their sum is always two.
        a = np.array([[1,-.5,-.5,0],[-.5,1,0,-.5]])
        fit = margin([[2,0],[0,2]],[[0,0]],a)
        self.assertEqual(fit["status"],"separated")
        self.assertAlmostEqual(fit["gap_lower_kms"],.5)
        self.assertAlmostEqual(fit["gap_upper_kms"],.5)
        np.testing.assert_allclose(fit["ring_sum_weights"],[.125,.125,-.125,-.125])

    def test_missing(self):
        self.assertEqual(margin([[]],[[]],np.empty((0,13)))["status"],"no_common_triplets")
        with self.assertRaises(ValueError):
            margin([[1]],[[np.nan]],[[1]])

    def test_orientation(self):
        from ngc1744_sky_margin import rotation_limit, oriented_score, RADII
        from ngc1744_beam_null import ANGLE
        report = dict(strict_per_sample_limit_kms=1.,triplet_weights=[1.],
                      triplets_kpc=[RADII[[0,2,4]].tolist()])
        sides = np.array([[[8.,10.]],[[1.,5.]]])
        report["rotation"] = rotation_limit(report,sides)
        self.assertEqual(report["rotation"]["joint_strict_limit_kms"],.5)
        los = np.full((2,len(RADII),len(ANGLE)),900.)
        los[0] += 60
        los[1] -= 60
        los[:,2] += 2.
        los[:,1] = np.nan
        for sign in (-1,1):
            self.assertAlmostEqual(oriented_score(report,sign*los+250),4.)
        self.assertIsNone(oriented_score(report,np.zeros_like(los)))
        los[1,2,1] = np.nan
        self.assertIsNone(oriented_score(report,los))
        sides[0,0,1] = -1
        self.assertEqual(rotation_limit(report,sides)["status"],"abstain")


class MatchedForecastTest(unittest.TestCase):
    def setUp(self):
        from ngc1744_sky import SETTINGS, CASES
        from ngc1744_sky_margin import MORPHS, FRAMES, RADII, contrast_weights
        self.tables = {name:[] for name in SETTINGS}
        self.cases = CASES
        self.rows = []
        indices,_ = contrast_weights(np.log10(RADII),2)
        for name in SETTINGS:
            for case in CASES:
                for m in MORPHS:
                    for i,idx in enumerate(indices):
                        a,b,c = RADII[idx]
                        key = dict(morphology=m,inner_kpc=a,middle_kpc=b,outer_kpc=c)
                        for frame in FRAMES:
                            self.rows.append(dict(**key,frame=frame,scenario=name+"_"+case,
                                                  max_ray_mismatch_dex=.03 if i==0 else .05))
                        self.tables[name].append(dict(**key,case=case,control="nfw",sigma_kms=0,
                            radial_kms=0,qumond_smoothed_los_kms=4,control_smoothed_los_kms=0,
                            qumond_side_difference_kms=10,control_side_difference_kms=8))

    def limits(self):
        from ngc1744_sky_margin import baryon_limits
        return baryon_limits(reversed(self.rows),self.tables,self.cases)

    def test_refit(self):
        from ngc1744_sky_margin import forecast
        limits = self.limits()
        narrow = forecast(self.tables,self.cases,limits,.03)["resolved"]
        self.assertEqual(narrow["n_used"],1)
        self.assertEqual(len(narrow["triplet_weights"]),1)
        self.assertAlmostEqual(narrow["gap_lower_kms"],1.)
        wide = forecast(self.tables,self.cases,limits,.05)["resolved"]
        full = forecast(self.tables,self.cases)["resolved"]
        self.assertEqual(wide["n_used"],9)
        self.assertEqual(wide["triplet_weights"],full["triplet_weights"])

    def test_frame_veto_and_missing_velocity(self):
        from ngc1744_sky_margin import forecast
        self.rows[1]["max_ray_mismatch_dex"] = ""
        self.tables[next(iter(self.tables))][9]["control_smoothed_los_kms"] = ""
        report = forecast(self.tables,self.cases,self.limits(),.03)
        self.assertEqual(len(report["resolved"]["invalid_baryons_kpc"]),1)
        self.assertEqual(len(report["circular"]["matched_missing_los_kpc"]),1)
        for m in ("resolved","circular"):
            self.assertEqual(report[m]["status"],"no_common_triplets")
            self.assertNotIn("triplet_weights",report[m])
            self.assertEqual(report[m]["rotation"]["status"],"no_common_triplets")

    def test_integrity(self):
        from ngc1744_sky_margin import forecast
        self.tables[next(iter(self.tables))][0]["outer_kpc"] += 1.
        with self.assertRaisesRegex(ValueError,"sky scenario"):
            forecast(self.tables,self.cases)
        for key,value in (("inner_kpc",0),("frame","origin_subtracted"),
                          ("scenario","unknown"),("max_ray_mismatch_dex","nan")):
            original = self.rows[0][key]
            self.rows[0][key] = value
            with self.assertRaises(ValueError):
                self.limits()
            self.rows[0][key] = original
        self.rows.pop()
        with self.assertRaisesRegex(ValueError,"Incomplete"):
            self.limits()

    def test_scalar_control_does_not_refit(self):
        from ngc1744_sky_margin import forecast, empirical_control
        report = forecast(self.tables,self.cases,self.limits(),.03)
        for rows in self.tables.values():
            for r in rows:
                r.update(empirical_smoothed_los_kms=3.,empirical_direct_los_kms=1.,
                         empirical_side_difference_kms=10.)
        first = next(iter(self.tables.values()))
        first[0]["empirical_side_difference_kms"] = -10.
        first[18]["empirical_smoothed_los_kms"] = ""
        first[36]["empirical_side_difference_kms"] = 0.
        first[54]["empirical_direct_los_kms"] = ""
        control = empirical_control(self.tables,report)["resolved"]
        self.assertEqual(control["counts"],dict(above=21,below=1,unavailable=1,
                                                 ambiguous_rotation=1,tie=0))
        self.assertAlmostEqual(control["rows"][0]["beam_shift_kms"],.5)
        self.assertNotIn("beam_shift_kms",control["rows"][3])
        self.assertEqual(report,forecast(self.tables,self.cases,self.limits(),.03))

    def test_tracer_control_fixed_boundary(self):
        from ngc1744_sky_margin import forecast, tracer_control
        report = forecast(self.tables,self.cases,self.limits(),.03)
        for rows in self.tables.values():
            for r in rows:
                r.update(clipped_qumond_smoothed_los_kms=3.,clipped_control_smoothed_los_kms=1.,
                         clipped_qumond_side_difference_kms=10.,clipped_control_side_difference_kms=.2)
        def run():
            return tracer_control(self.tables,report)["resolved"]
        self.assertAlmostEqual(run()["joint_strict_limit_kms"],.1)
        first = next(iter(self.tables.values()))
        first[0]["clipped_qumond_smoothed_los_kms"] = 1.
        first[18]["clipped_control_side_difference_kms"] = 0.
        first[36]["clipped_control_smoothed_los_kms"] = ""
        result = run()
        self.assertEqual(result["status"],"abstain")
        self.assertNotIn("joint_strict_limit_kms",result)
        self.assertEqual(result["rows"][0]["status"],"threshold_lost")
        self.assertEqual(result["rows"][3]["status"],"rotation_not_preserved")
        self.assertEqual(result["rows"][5]["status"],"unavailable")

    def test_scalar_tracer_ambiguity(self):
        import json
        from ngc1744_sky_margin import forecast,empirical_control,empirical_tracer,tracer_control
        report = forecast(self.tables,self.cases,self.limits(),.03)
        frozen = json.dumps(report,sort_keys=True)
        for rows in self.tables.values():
            for r in rows:
                r.update(empirical_smoothed_los_kms=1.,empirical_direct_los_kms=1.,
                         empirical_side_difference_kms=10.,clipped_empirical_smoothed_los_kms=1.,
                         clipped_empirical_side_difference_kms=.2,clipped_qumond_smoothed_los_kms=3.,
                         clipped_control_smoothed_los_kms=1.,clipped_qumond_side_difference_kms=10.,
                         clipped_control_side_difference_kms=10.)
        def run():
            result = empirical_tracer(self.tables,report,empirical_control(self.tables,report),
                                      tracer_control(self.tables,report))
            json.dumps(result,allow_nan=False)
            self.assertEqual(json.dumps(report,sort_keys=True),frozen)
            return result["resolved"]
        self.assertAlmostEqual(run()["joint_strict_limit_kms"],.1)
        first = next(iter(self.tables.values()))[0]
        first["clipped_empirical_smoothed_los_kms"] = 3.
        row = run()
        self.assertTrue(row["paired"][0]["opposite_classifications"])
        self.assertEqual(row["status"],"abstain")
        first["clipped_empirical_smoothed_los_kms"] = 1.
        for key,value in (("clipped_empirical_side_difference_kms",-1.),
                          ("clipped_empirical_side_difference_kms",0.),
                          ("clipped_empirical_smoothed_los_kms",""),
                          ("clipped_qumond_smoothed_los_kms",""),
                          ("clipped_control_side_difference_kms",0.)):
            old = first[key]
            first[key] = value
            self.assertNotIn("joint_strict_limit_kms",run())
            first[key] = old
