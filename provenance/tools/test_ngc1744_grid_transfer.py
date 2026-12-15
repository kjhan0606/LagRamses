import unittest
from ngc1744_grid_transfer import CASES, FRAMES, evaluate, index


class TransferTest(unittest.TestCase):
    def setUp(self):
        fit = dict(rotation=dict(status="conditional",joint_strict_limit_kms=.2),
                   triplets_kpc=[[1,2,3],[3,4,5]],triplet_weights=[.1,-.1],qumond_above_kms=.5)
        self.report = dict(required_frames=list(FRAMES),tolerance_dex=.03,resolved=fit,
                           circular=dict(rotation=dict(status="abstain")))
        self.rays = {}
        self.grids = {"fine":{},"wide":{}}
        for grid,table in self.grids.items():
            for case in CASES:
                for i,t in enumerate(fit["triplets_kpc"]):
                    k = ("resolved",tuple(t))
                    table[k+(case,)] = dict(qumond_smoothed_los_kms=[8,2][i],
                        control_smoothed_los_kms=[3,1][i],qumond_side_difference_kms=10,
                        control_side_difference_kms=5)
                    for f in FRAMES:
                        self.rays[k+(grid+"_"+case,f)] = dict(max_ray_mismatch_dex=".03")
        self.last = self.grids["wide"]["resolved",(3,4,5),"D"]

    def run_fit(self):
        result = evaluate(self.report,self.rays,self.grids)
        self.assertEqual(result["circular"]["status"],"no_oriented_score")
        return result["resolved"]

    def test_joint_bound(self):
        result = self.run_fit()
        self.assertEqual(len(result["rows"]),16)
        self.assertAlmostEqual(result["joint_strict_limit_kms"],.1)
        self.last["control_side_difference_kms"] = -4.9
        self.assertAlmostEqual(self.run_fit()["joint_strict_limit_kms"],.025)

    def test_unrestricted_is_a_separate_score(self):
        with self.assertRaises(ValueError):
            evaluate(self.report,self.rays,self.grids,unrestricted=True)
        full = {m:self.report[m] for m in ("resolved","circular")}
        for item in self.rays.values():
            item["max_ray_mismatch_dex"] = ""
        self.assertEqual(self.run_fit()["status"],"abstain")
        def check():
            return evaluate(full,self.rays,self.grids,unrestricted=True)["resolved"]
        self.assertEqual(check()["status"],"preserved")
        self.last["control_smoothed_los_kms"] = ""
        self.assertEqual(check()["status"],"abstain")

    def test_no_refit_or_reselection(self):
        for name,value,status in (("control_smoothed_los_kms",-2,"threshold_lost"),
                                  ("control_smoothed_los_kms","","missing_projection"),
                                  ("control_side_difference_kms",-5,"rotation_lost")):
            previous = self.last[name]
            self.last[name] = value
            result = self.run_fit()
            self.assertEqual(result["status"],"abstain")
            self.assertEqual(result["rows"][-1]["status"],status)
            self.assertNotIn("joint_strict_limit_kms",result)
            self.last[name] = previous
        for value in ("",".03001"):
            list(self.rays.values())[-1]["max_ray_mismatch_dex"] = value
            self.assertEqual(self.run_fit()["rows"][-1]["status"],"unmatched")

    def test_broken_inputs(self):
        row = dict(morphology="resolved",inner_kpc=1,middle_kpc=2,outer_kpc=3,
                   case="A",control="nfw",sigma_kms=0,radial_kms=0)
        with self.assertRaises(ValueError):
            index([row,row])
        self.last["control_smoothed_los_kms"] = "nan"
        with self.assertRaises(ValueError):
            self.run_fit()

    def test_product_directories(self):
        import json
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from ngc1744_grid_transfer import transfer
        from ngc1744_centres import write_csv
        import numpy as np
        from ngc1744_sky_margin import MORPHS, RADII, contrast_weights
        from ngc1744_sky import SETTINGS
        from ngc1744_sky_margin import forecast, baryon_limits
        indices,_ = contrast_weights(np.log10(RADII),2)
        rows, rays = [], []
        for case in CASES:
            for m in MORPHS:
                for idx in indices:
                    a,b,c = RADII[idx]
                    key = dict(morphology=m,inner_kpc=a,middle_kpc=b,outer_kpc=c)
                    rows.append(dict(**key,case=case,control="nfw",sigma_kms=0,radial_kms=0,
                        qumond_smoothed_los_kms=4,control_smoothed_los_kms=0,
                        control_side_difference_kms=5,qumond_side_difference_kms=6))
                    for f in FRAMES:
                        rays.append(dict(**key,frame=f,scenario=case,max_ray_mismatch_dex=.02))
        def scenarios(names):
            return [dict(r,scenario=name+"_"+r["scenario"]) for name in names for r in rays]
        with TemporaryDirectory() as tmp:
            sky,base,grid = [Path(tmp)/x for x in ("sky","base","grid")]
            for folder in (sky/"harmonic_zero",base,grid/"fine",grid/"wide"):
                folder.mkdir(parents=True)
                write_csv(folder/"beam_cases.csv",rows)
            write_csv(grid/"ray_terms.csv",scenarios(["base","fine","wide"]))
            skyrows = scenarios(SETTINGS)
            write_csv(sky/"ray_terms.csv",skyrows)
            limits = baryon_limits(skyrows,SETTINGS,CASES)
            reports = {str(t):forecast(dict.fromkeys(SETTINGS,rows),CASES,limits,t) for t in (.03,.05)}
            (sky/"los_equal_gbar.json").write_text(json.dumps(reports,allow_nan=False))
            output = transfer(sky,base,grid)
            json.dumps(output,allow_nan=False)
            for report in output.values():
                for m in MORPHS:
                    self.assertEqual(report[m]["status"],"preserved")
            full = forecast(dict.fromkeys(SETTINGS,rows),CASES)
            (sky/"los_margin.json").write_text(json.dumps(full,allow_nan=False))
            extra = transfer(sky,base,grid,include_unrestricted=True)
            self.assertEqual(extra.pop("unrestricted"),output["0.03"])
            self.assertEqual(extra,output)
            rows[0]["control_smoothed_los_kms"] = 3
            base = Path(tmp)/"changed"
            base.mkdir()
            write_csv(base/"beam_cases.csv",rows)
            with self.assertRaisesRegex(ValueError,"nominal projected"):
                transfer(sky,base,grid)
