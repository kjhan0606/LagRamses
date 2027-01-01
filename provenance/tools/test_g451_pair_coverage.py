"""Cross-check the merged G451 birth census with an independent tagged sample."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py

from g451_sf_coverage import ZONES, verify_region


class RegionCensus(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "header.h5"
        with h5py.File(self.path, "x") as f:
            f.create_group("header").attrs.update(omega_m=.25, omega_b=.05, mass_sph=.2 / 8**12)
        # One high peak outside the target and another inside the target.
        # The peak untagged cell must not be used in the tagged comparison.
        zones = {key: dict(mass_code=mass, leaves=count, peak=dict(nh_cm3=peak),
                           counts=dict(dense=dense))
                 for key, mass, count, peak, dense in zip(
                     ZONES, (.1, .04, .01, .05), (10, 1, 3, 2), (70., 8., 15., 4.),
                     (4, 1, 2, 1), strict=True)}
        self.data = dict(birth_coverage=dict(model="l", step=10, redshift=9.,
                                             nbar_cm3=.001, nism_cm3=1., zones=zones,
                                             cuts=dict(eligible=1)),
                         gas_refinement=dict(gas_mass_unit_msun=100., birth_mass_floor_nh_cm3=2.),
                         full=dict(density_over_mean=.06 * 256**3 / 2015 / .2))
        self.ref = dict(step=10, aexp=.1, nbar_cm3=.001, nism_cm3=1.,
                        mass_sph_code=.2 / 8**12, event_msun=10., required_mass_nh_cm3=2.,
                        tagged_by_level={"19": 2, "20": 1}, peak_sf_nh_cm3=8.,
                        tagged_cuts=dict(dense=2, all_cuts=1))

    def test_no_second_cell_pass(self):
        # There are no cell datasets in this file.
        verify_region(self.path, "l", self.data, self.ref)
        with self.assertRaises(ValueError):
            verify_region(self.path, "q", self.data, self.ref)

    def test_independent_measurement_disagreement(self):
        for key in self.ref:
            with self.subTest(key=key), self.assertRaises((AssertionError, ValueError)):
                changed = deepcopy(self.ref)
                if isinstance(changed[key], dict):
                    changed[key][next(iter(changed[key]))] += 1
                else:
                    changed[key] *= 2
                verify_region(self.path, "l", self.data, changed)

    def test_wrong_region_or_eligible_count(self):
        bad = deepcopy(self.data)
        bad["birth_coverage"]["zones"]["inside_untagged"]["mass_code"] *= 2
        with self.assertRaises(AssertionError):
            verify_region(self.path, "l", bad, self.ref)
        self.data["birth_coverage"]["cuts"]["eligible"] = 0
        with self.assertRaises(AssertionError):
            verify_region(self.path, "l", self.data, self.ref)


if __name__ == "__main__":
    unittest.main()
