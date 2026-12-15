"""Compare gas and gravity on the very same pilot rings through a synthetic beam."""
import json
import unittest
from copy import deepcopy

import numpy as np

from test_zoom_pair_power import fixture, noise, forecast
from test_zoom_pilot import plan


def sample():
    data = fixture()
    r = np.array(plan(data)["radii_kpc"])
    data["octants"] = {}
    for name,case in data["cases"].items():
        case["azimuths_rad"] = (np.arange(16)*np.pi/8).tolist()
        q = np.array(case["fields"]["qumond"]["median_m_s2"])
        h = np.array(case["fields"]["halo"]["median_m_s2"])
        speed = 60*np.sqrt(h*r/1.e-10)
        def profiles(factor):
            return dict(halo=speed.tolist(),native=speed.tolist(),
                        qumond=(speed*(q/h)**(.5*factor)).tolist(),
                        gas=(-speed*(q/h)**.5).tolist())
        def series(factor):
            row = dict(radii_kpc=r.tolist(),azimuth_count=8,point_kms=profiles(1.),
                       convolved_kms=profiles(factor))
            row["all_angles"] = dict(deepcopy(row),azimuth_count=16)
            return dict(first_harmonic=row)
        data["octants"][name] = dict(beam=series(.5),slab=series(.25))
    return data


def analyze(data):
    out = forecast(data,noise(data),.05,pilot=plan(data))
    json.dumps(out,allow_nan=False)
    return out["tracer_profile"]


class ProjectedShape(unittest.TestCase):
    def test_attenuation_and_reversal(self):
        part = analyze(sample())
        for view in part["projection"].values():
            for i,rows in enumerate(view.values()):
                key = "qumond_minus_native"
                d = rows["force"]["distances"][key]["shape"]
                self.assertAlmostEqual(d,part["shape"]["model_distances"][i][-1])
                self.assertGreater(d,0.)
                self.assertAlmostEqual(rows["point"]["from_previous"][key]["shape"]["shift_norm"],0.)
                self.assertAlmostEqual(rows["beam"]["distances"][key]["shape"],.5*d)
                self.assertAlmostEqual(rows["slab"]["distances"][key]["shape"],.25*d)
                shift = rows["slab"]["from_previous"][key]["shape"]
                self.assertAlmostEqual(shift["signed_parallel_shift"],-.25*d)
                self.assertAlmostEqual(shift["perpendicular_shift"],0.)
                self.assertIsNone(rows["point"]["replace_native_with_gas"]["shape"]["cosine"])
                self.assertAlmostEqual(rows["beam"]["replace_native_with_gas"]["shape"]["cosine"],-1.)

    def test_missing_or_reversing(self):
        data = sample()
        row = data["octants"]["wide"]["beam"]["first_harmonic"]
        row["convolved_kms"]["native"][3] = None
        row["all_angles"]["convolved_kms"]["gas"][1] *= -1
        views = analyze(data)["projection"]
        sparse = views["octants"]["wide"]
        self.assertEqual(sparse["beam"]["rejected"]["native"]["ring_indices"],[3])
        self.assertIn("qumond_minus_gas",sparse["beam"]["distances"])
        self.assertIsNone(sparse["slab"]["from_previous"]["qumond_minus_native"])
        dense = views["all_angles"]["wide"]["beam"]
        self.assertIn("qumond_minus_native",dense["distances"])
        self.assertIsNone(dense["replace_native_with_gas"])
        self.assertEqual(dense["rejected"]["gas"]["reason"],"zero_or_inconsistent_rotation")

    def test_transverse_gas_shift(self):
        data = sample()
        gas = data["octants"]["base"]["beam"]["first_harmonic"]["convolved_kms"]["gas"]
        gas[2] *= 1.05
        beam = analyze(data)["projection"]["octants"]["base"]["beam"]
        shift = beam["replace_native_with_gas"]["shape"]
        self.assertGreater(shift["perpendicular_shift"], 0.)
        self.assertAlmostEqual(shift["shift_norm"], np.hypot(
            shift["signed_parallel_shift"], shift["perpendicular_shift"]))
        self.assertAlmostEqual(shift["shift_norm"], beam["distances"]["gas_minus_native"]["shape"])

    def test_gravity_weights_survive_projection_unchanged(self):
        data = sample()
        gravity = deepcopy(data)
        del gravity["octants"]
        baseline = analyze(gravity)
        part = analyze(data)
        self.assertEqual(baseline, {k:v for k,v in part.items() if k != "projection"})
        for view in part["projection"].values():
            for rows in view.values():
                for name in ("shape","bends","outside_bends"):
                    def score(stage, control):
                        return rows[stage]["frozen_scores"][name]["qumond_minus_"+control]
                    original = score("force","native")
                    self.assertGreater(original,0.)
                    self.assertAlmostEqual(score("point","gas"),0.)
                    self.assertAlmostEqual(score("beam","native"),.5*original)
                    self.assertAlmostEqual(score("beam","gas"),-.5*original)
                    self.assertAlmostEqual(score("slab","gas"),-.75*original)

    def test_no_direction_for_identical_force_models(self):
        data = sample()
        for case in data["cases"].values():
            case["fields"]["qumond"] = deepcopy(case["fields"]["halo"])
        view = analyze(data)["projection"]["all_angles"]
        for rows in view.values():
            for row in rows.values():
                self.assertTrue(all(v is None for v in row["frozen_scores"].values()))

    def test_replay_rejects_changed_inputs(self):
        data = sample()
        gravity = deepcopy(data)
        del gravity["octants"]
        n, p = noise(data),plan(data)
        lock = forecast(gravity,n,.05,pilot=p)["force_sha256"]
        def replay():
            return forecast(data,n,.05,pilot=p,force_lock=lock)
        data["native"]["octants"] = {"gas": [42.]}
        data["native"]["midplane_gas"] = {"rings": []}
        self.assertTrue(replay()["force_lock_verified"])
        gas = data["octants"]["wide"]["beam"]["first_harmonic"]["convolved_kms"]["gas"]
        gas[3] = None
        self.assertEqual(replay()["force_sha256"],lock)
        n["log10_acceleration_covariance_dex2"][1][1] *= 1.1
        with self.assertRaisesRegex(ValueError,"lock mismatch"):
            replay()
        n = noise(data)
        data["cases"]["fine"]["source"]["snapshot"] = "other"
        with self.assertRaisesRegex(ValueError,"Unmatched"):
            replay()

    def test_planned_footprint_and_replay(self):
        from test_zoom_pair_power import many
        data = many()
        p,n = plan(data),noise(data)
        r = p["radii_kpc"]
        view = dict(indices=[3,6,9],inclination_deg=45.,systemic_kms=[0.,0.,0.],
                    azimuths=8,beam_cov_kpc2=[[.01,0.],[0.,.01]])
        covered = list(range(1,12))
        data["projection_plan"] = dict(view=view,covered_indices=dict(beam=covered))
        for case in data["cases"].values():
            case["azimuths_rad"] = (np.arange(8)*np.pi/4).tolist()
        blind = forecast(data,n,.03,pilot=p)
        self.assertGreater(blind["counts"]["outside_projection"],0)
        self.assertEqual(blind["used_radii_kpc"],r[1:-1])
        speeds = {key:[20.]*len(r) for key in ("halo","native","gas","qumond")}
        row = dict(covered_indices=covered,radii_kpc=r,azimuth_count=8,
                   point_kms=speeds,convolved_kms={k:[None]+v[1:-1]+[None] for k,v in speeds.items()})
        data["native"]["octants"] = dict(view=deepcopy(view))
        data["octants"] = {k:dict(beam=dict(first_harmonic=row,cutoff_sigma=5.)) for k in data["cases"]}
        def replay():
            return forecast(data,n,.03,pilot=p,force_lock=blind["force_sha256"])
        self.assertTrue(replay()["projection_plan_verified"])
        data["native"]["octants"]["view"]["inclination_deg"] = 46.
        with self.assertRaisesRegex(ValueError,"geometry changed"):
            replay()
        view["inclination_deg"] = 46.
        with self.assertRaisesRegex(ValueError,"lock mismatch"):
            replay()
