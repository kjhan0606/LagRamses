import unittest

from lcdm_g434_raw_check import check, MARKED, TRACE


def geometry(z):
    levels = {}
    for level, count in enumerate(MARKED, 8):
        baseline = z == 49 and level == 12
        gas = dict(min=-1.2 if baseline else -.5,
                   delta_le_minus_one_count=34 if baseline else 0,
                   below_tenth_background_count=80 if baseline else 0)
        levels[str(level)] = dict(refmap_marked_fields=dict(cell_count=count, ic_deltab=gas))
    return dict(candidate_group=434, initial_redshift=z, levels=levels, traced_parent_cells=2196,
                status="GRAFIC_GEOMETRY_AND_FINITE_FIELDS_CHECKED",
                domain_shift_base_cells_xyz=[-50, 119, 10])


class RawCheck(unittest.TestCase):
    def setUp(self):
        self.old, self.new = geometry(49), geometry(99)
        self.trace = dict(traced_children=TRACE, domain_shift_xyz=[-50, 119, 10],
                          z49=dict(min_delta=-1.1, nonpositive=2, below_floor=20),
                          z99=dict(min_delta=-.4, nonpositive=0, below_floor=0),
                          nonpositive_transitions=dict(resolved=2, persistent=0, new=0),
                          floor_transitions=dict(resolved=20, persistent=0, new=0))

    def test_partition(self):
        result = check(self.old, self.new, self.trace)
        self.assertEqual(result["z49"]["marked_L12_outside_trace"]["nonpositive"], 32)

    def test_transition_mismatch(self):
        self.trace["floor_transitions"]["new"] = 1
        self.assertRaises(ValueError, check, self.old, self.new, self.trace)

    def test_wrong_mask(self):
        self.new["levels"]["9"]["refmap_marked_fields"]["cell_count"] -= 1
        self.assertRaises(ValueError, check, self.old, self.new, self.trace)

    def test_impossible_outside_population(self):
        self.trace["z49"]["below_floor"] = 79
        self.trace["floor_transitions"]["resolved"] = 79
        self.assertRaises(ValueError, check, self.old, self.new, self.trace)

    def test_reversed_epochs(self):
        self.assertRaises(ValueError, check, self.new, self.old, self.trace)
