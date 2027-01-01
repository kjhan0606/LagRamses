"""Exercise the G451 mass comparison with archived references and artificial inputs."""
from copy import deepcopy
from pathlib import Path
import unittest

import g451_gas_growth as gas


class GasGrowth(unittest.TestCase):
    def setUp(self):
        self.ic = dict(target="g451", mode="models", z=99, seed=str(gas.SEED),
                       left="LCDM baryons", right="QUMOND baryons",
                       weighting="equal volume within the traced parent cells")
        self.snap = dict(mode="compare", aexp=gas.EPOCH, models={})
        for level, delta in ((12, .1), (13, .2)):
            self.ic[f"level_{level}"] = dict(cells=gas.COUNT * 8**(level-8),
                density_contrast=dict(mean_left=[delta], mean_right=[-delta]))
        for m, jobs in gas.WRITERS.items():
            paths = [f"/gpfs/kjhan/RAR_QUMOND/runs/g451_l{lev}_epoch_{m}_{job}/output_00001/data_00001.h5"
                     for lev, job in zip((12, 13), jobs)]
            d = dict(parent_cells=gas.COUNT)
            state = dict(aexp=gas.EPOCH, births=0, active_stars=0)
            for level, delta in ((12, .1), (13, .2)):
                d[f"l{level}_density_over_box_mean"] = (1+delta)*1.03 if m == "l" else (1-delta)*.995
            self.snap["models"][m] = dict(l12=state, l13=state.copy(), shared_l12_fields=["ic_deltab"],
                                          snapshots=paths, region_differences=dict(full=d))

    def result(self):
        ref = dict(l=gas.growth(1., 1.02), q=gas.growth(1., .99))
        return gas.compare(ref, gas.matched(self.ic, self.snap))

    def test_each_run_has_its_own_initial_density(self):
        result = self.result()
        self.assertTrue(result["lcdm_gain_qumond_loss_both_resolutions"])
        self.assertAlmostEqual(result["q_minus_l"]["l13"], -.035)
        for v in result["change_with_added_level"].values():
            self.assertAlmostEqual(v, 0.)
        self.assertAlmostEqual(result["change_at_fixed_level"]["q_minus_l"], -.005)

    def test_negative_contrast_alone_is_insufficient(self):
        # QUMOND gains less gas than LCDM. The contrast remains negative.
        row = self.snap["models"]["q"]["region_differences"]["full"]
        for factor in (1., 1.01):
            row["l13_density_over_box_mean"] = .8 * factor
            result = self.result()
            self.assertLess(result["q_minus_l"]["l13"], 0.)
            self.assertFalse(result["lcdm_gain_qumond_loss_both_resolutions"])

    def test_bad_inputs(self):
        for field, value in (("mode", "replay"), ("aexp", .02)):
            with self.assertRaises(ValueError):
                gas.matched(self.ic, dict(self.snap, **{field: value}))
        for key, value in (("active_stars", 2), ("births", 1), ("aexp", .01)):
            other = deepcopy(self.snap)
            other["models"]["q"]["l13"][key] = value
            with self.assertRaises(ValueError):
                gas.matched(self.ic, other)
        for value in (0., -1., float("inf"), float("nan")):
            with self.assertRaises(ValueError):
                gas.growth(1., value)

    def test_wrong_volume_or_repeated_writers(self):
        other = deepcopy(self.ic)
        other["level_13"]["cells"] -= 1
        with self.assertRaises(ValueError):
            gas.matched(other, self.snap)
        paths = self.snap["models"]["q"]["snapshots"]
        paths[1] = paths[0]
        with self.assertRaises(ValueError):
            self.result()


if __name__ == "__main__":
    unittest.main()
