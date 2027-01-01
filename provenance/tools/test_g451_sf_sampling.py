"""Fixed-gas comparison of two stellar event masses in the G451 census."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from g451_sf_coverage import BirthCoverage


def coverage(first, model):
    with TemporaryDirectory() as tmp:
        parent = Path(tmp)
        output = parent / "output_00005"
        output.mkdir()
        mode = "rar_composite_birth" if model == "q" else "rar_adaptive_birth"
        (parent/"effective.nml").write_text(
            "n_star=1\ndel_star=200\nm_star=.1\nf_w=0\ngamma=1.666666666666667\n"
            "rar_birth_level=20\nrar_birth_cut=.5\neps_star=.01\n"
            f"{mode}=.true.\nrar_early_gas_refine=.true.\nsf_virial=.false.\n"
            "pressure_fix=.false.\ncooling=.true.\nm_refine=12*8.\n")
        (output/"info_00005.txt").write_text("unit_l=1e24\nunit_t=1e16\nunit_d=1e-25\n")
        om = .05 if model == "q" else .32
        return BirthCoverage(output/"data_00005.h5", model,
            dict(aexp=.025, omega_m=om, omega_b=.05, mass_sph=.05/om*8.**(-first),
                 qumond_initial_particle_level=first), first)


def feed(c, level, density, tag, inside, temperature):
    # Supply interleaved ghost entries to check the dense leaf indexing.
    d = np.array(density, float)
    slots = 2*np.arange(len(d)) + 1
    gas = {f"uold_{i}": np.zeros(len(d)*2) for i in (2, 3, 4, 5)}
    gas["uold_5"][slots] = d*np.array(temperature)/c.tunit
    c.add(level, np.zeros((len(d), 3)), np.array(inside, bool), d, np.array(tag),
          gas, slice(None), slots)


class SamplingTests(unittest.TestCase):
    def test_same_gas_two_event_masses(self):
        for model in ("l", "q"):
            samples = []
            for level in (12, 13):
                c = coverage(level, model)
                floor = .2*(c.ob/c.om)*8**7
                feed(c, 20, [floor, 8*floor, 2*floor, 10*floor, 10*floor, 1.],
                     [1, 1, .75, .5, 1, 1], [1, 1, 0, 1, 1, 1],
                     [100, 100, 100, 100, 3.e4, 100])
                feed(c, 20, [np.nextafter(floor, 0.), np.nextafter(8*floor, 0.)],
                     [1, 1], [0, 0], [100, 100])
                feed(c, 19, [floor], [1], [1], [100])
                result = c.refinement()["birth_mass_census"]
                self.assertEqual(result["minimum_gas_msun"]["l12"], 8*result["minimum_gas_msun"]["l13"])
                sample = result["regions"]
                samples.append(sample)
                self.assertEqual(sample["all_tagged"]["cells"],
                                 dict(below_level_20=1, below_both_floors=1, l13_only=3, both=1))
                inner = sample["inside_tagged"]
                self.assertAlmostEqual(inner["rate_fraction_l13_only_among_l13"], 1/(1+8**1.5))
                self.assertAlmostEqual(inner["rate_fraction_of_cool_dense"]["below_level_20"], 8/(9+8**1.5))
                self.assertAlmostEqual(inner["gas_msun"]["l13_only"], result["minimum_gas_msun"]["l13"])
                self.assertEqual(sample["outside_tagged"]["rate_fraction_l13_only_among_l13"], 1.)
                self.assertEqual(sum(b["counts"]["eligible"] for b in c.bins), 1 if level == 12 else 4)
                json.dumps(result, allow_nan=False)
            self.assertEqual(samples[0], samples[1])

    def test_no_eligible_gas(self):
        c = coverage(12, "l")
        feed(c, 13, [1.], [1.], [1], [50])
        row = c.refinement()["birth_mass_census"]["regions"]["all_tagged"]
        self.assertIsNone(row["rate_fraction_l13_only_among_l13"])
        self.assertTrue(all(v is None for v in row["rate_fraction_of_cool_dense"].values()))
        self.assertEqual(sum(row["gas_msun"].values()), 0.)

    def test_missing_or_corrupt_counts(self):
        c = coverage(13, "q")
        for density, group in ((1., 2), (np.inf, 3), (0., 3)):
            with self.assertRaises(ValueError):
                c.sampling.add(20, np.array([density]), np.array([group]))
        c.bins[3]["counts"]["eligible"] += 1
        with self.assertRaisesRegex(ValueError, "eligibility"):
            c.refinement()
