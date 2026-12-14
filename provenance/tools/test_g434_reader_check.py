import unittest

from lcdm_g434_reader_check import compare, LEVELS


class ReaderCheck(unittest.TestCase):
    def setUp(self):
        self.raw = dict(candidate_group=434, initial_redshift=99, levels={})
        self.report = dict(status="detailed", cosmology=dict(initial_aexp=.01), levels=[])
        self.leaves = dict.fromkeys(LEVELS, 800)
        for n in LEVELS:
            gas = dict(min=-.5, max=.5, delta_le_minus_one_count=0, below_tenth_background_count=0)
            self.raw["levels"][str(n)] = dict(fields=dict(ic_deltab=gas),
                refmap_marked_fields=dict(ic_deltab=gas.copy()))
            self.report["levels"].append(dict(level=n, dfact=1, floor=.0156513333,
                minimum=.0782566667, active_nonpositive=0, active_floored=0, leaf_floored=0,
                leaf_nonpositive=0, leaf_positive_below_floor=0, leaf_added_mass_msun=0.,
                active_added_mass_code=0., leaf_added_mass_code=0.))

    def test_outside_mask(self):
        self.raw["levels"]["12"]["fields"]["ic_deltab"].update(
            min=-1.2, delta_le_minus_one_count=2, below_tenth_background_count=4)
        self.report["levels"][-1].update(minimum=-.0156513333, active_nonpositive=1,
            active_floored=1, leaf_nonpositive=1, leaf_floored=1,
            active_added_mass_code=4e-13, leaf_added_mass_code=4e-13, leaf_added_mass_msun=800.)
        result = compare(self.raw, self.report, self.leaves)["levels"][-1]
        self.assertEqual((result["marked_nonpositive"], result["leaf_nonpositive"]), (0, 1))

    def test_missed_base_minimum(self):
        self.report["levels"][0]["minimum"] = .1
        self.assertRaises(ValueError, compare, self.raw, self.report, self.leaves)

    def test_outside_range(self):
        self.report["levels"][2]["minimum"] = .01
        self.assertRaises(ValueError, compare, self.raw, self.report, self.leaves)

    def test_spurious_correction(self):
        self.report["levels"][2]["active_floored"] = 1
        self.assertRaises(ValueError, compare, self.raw, self.report, self.leaves)

    def test_finest_level_has_no_children(self):
        self.raw["levels"]["12"]["fields"]["ic_deltab"].update(
            min=-.95, below_tenth_background_count=1)
        self.report["levels"][-1].update(minimum=.008, active_floored=1)
        self.assertRaises(ValueError, compare, self.raw, self.report, self.leaves)
