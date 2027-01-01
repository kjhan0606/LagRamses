"""Synthetic checks for the native tracer sensitivity in the G451 comparison."""
import json
import math
import unittest

from g451_gas_weights import ring_weights
from g451_joint_rar import joint_intervals
from ramses_snapshot_units import M_PER_KPC
from test_g451_joint_rar import fixture


def sample(r, v, f, ratio):
    t = v*ratio
    u = (v-f*t)/(1-f) if f < 1 else 0.
    def part(w, speed):
        return dict(sampled_density_fraction=w, mean_vphi_km_s=speed if w else None,
                    sigma_vphi_km_s=0. if w else None)
    return dict(radius_kpc=r, vphi_kms=v, sigma_phi_kms=math.sqrt(f*(1.-f))*abs(t-u),
                g_rot=(1000*v)**2/(r*M_PER_KPC),
                gas_tracer=dict(tagged=part(f,t), untagged=part(1-f,u)))


def case():
    args = fixture()
    for profile in args[0]["profiles"].values():
        for model in profile["models"].values():
            for ring in model["rings"]:
                ring.update(sample(ring["radius_kpc"], ring["vphi_kms"], 1., 1.))
    return args


def result(args):
    interval, = joint_intervals(*args)["intervals"]
    report = interval["native_gas_weights"]
    json.dumps(report, allow_nan=False)
    return report


class GasWeights(unittest.TestCase):
    def test_variance_and_strict_sign_limit(self):
        row = sample(2., -15., .5, 0.)
        data = ring_weights(row)
        self.assertAlmostEqual(data["sign_guaranteed_above_fraction"], .5)
        self.assertEqual(data["status"], "reversed_or_zero")
        self.assertIsNone(data["tagged_shift_dex"])
        self.assertAlmostEqual(data["between_mean_variance_fraction"], 1.)
        row["gas_tracer"]["tagged"]["sigma_vphi_km_s"] = 30.
        row["sigma_phi_kms"] = math.sqrt(675.)
        self.assertAlmostEqual(ring_weights(row)["between_mean_variance_fraction"], 1./3.)

    def test_bad_inputs(self):
        for field in ("g_rot", "sigma_phi_kms", "vphi_kms"):
            row = sample(1., 2., .5, .8)
            row[field] *= 2
            with self.assertRaises(ValueError):
                ring_weights(row)
        for key, value in (("sampled_density_fraction", .2), ("mean_vphi_km_s", float("nan")),
                           ("sigma_vphi_km_s", -1.)):
            row = sample(1., 2., .5, .8)
            row["gas_tracer"]["tagged"][key] = value
            with self.assertRaises(ValueError):
                ring_weights(row)

    def test_signed_speed_shift_and_missing(self):
        self.assertAlmostEqual(ring_weights(sample(2., -3., .4, .8))["tagged_shift_dex"], 2*math.log10(.8))
        self.assertEqual(ring_weights(sample(2., 3., 0., 0.))["status"], "absent")
        self.assertEqual(result(fixture())["status"], "no_common_signed_tracer_support")

    def test_complete_tagging(self):
        data = result(case())
        self.assertTrue(data["all_gas_m_s2"]["q_above_l"])
        self.assertEqual(data["independent_weights_m_s2"], data["all_gas_m_s2"])
        self.assertEqual(data["tagged_m_s2"], data["all_gas_m_s2"])

    def test_sign_flip_in_one_resolution(self):
        args = case()
        row = args[0]["profiles"]["l12"]["models"]["q"]["rings"][2]
        row.update(sample(row["radius_kpc"], row["vphi_kms"], .05, -1.))
        data = result(args)
        self.assertEqual(data["rings"]["l12"]["q"][0]["status"], "reversed_or_zero")
        self.assertIsNone(data["independent_weights_m_s2"])
        self.assertIsNone(data["tagged_m_s2"])
        self.assertTrue(data["all_gas_m_s2"]["q_above_l"])

    def test_opposite_shifts_require_mixed_endpoints(self):
        args = case()
        rows = args[0]["profiles"]["l13"]["models"]
        # The two pure choices change Q-L equally, but one endpoint
        # can increase L and the other decrease Q independently.
        for m, start in (("l",5), ("q",7)):
            for i, ratio in enumerate((1.5, 1./1.5)):
                row = rows[m]["rings"][start+i]
                row.update(sample(row["radius_kpc"], row["vphi_kms"], .25, ratio))
        data = result(args)
        self.assertTrue(data["tagged_m_s2"]["q_above_l"])
        self.assertIsNone(data["independent_weights_m_s2"]["q_above_l"])

    def test_partial_interval_and_mesh_choice(self):
        args = case()
        row = args[0]["profiles"]["l13"]["models"]["q"]["rings"][7]
        row.update(sample(row["radius_kpc"], row["vphi_kms"], .25, .5))
        data = result(args)
        lo, hi = data["independent_weights_m_s2"]["q_above_l"]
        self.assertAlmostEqual(math.log10(lo), -10.49)
        # Check the most restrictive
        # crossing over all nine pairs independently.
        crosses = [-10.5 + q + .5*(.2+l-q)/(2*math.log10(2))
                   for l in (-.01,0,.01) for q in (-.01,0,.01)]
        self.assertAlmostEqual(math.log10(hi), min(crosses), places=9)


if __name__ == "__main__":
    unittest.main()
