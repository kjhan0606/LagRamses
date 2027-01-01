import unittest

from g451_field_terms import split, resolved_rows, RADII


def fields(total, nl, nq, ql, qq):
    return dict(newtonian_gas_and_cdm=total, newtonian_lcdm_gas=nl, newtonian_qumond_gas=nq,
                qumond_lcdm_gas=ql, qumond_qumond_gas=qq)


class SplitTest(unittest.TestCase):
    def test_no_change_of_source(self):
        d = split(fields(8, 1, 1, -2, -2))
        self.assertEqual(d["terms"], dict(remove_cdm=-7, change_law=-3, change_gas=0))
        self.assertEqual(d["interaction"], 0)

    def test_no_change_of_law(self):
        d = split(fields(-3, -3, 4, -3, 4))
        self.assertEqual(d["terms"], dict(remove_cdm=0, change_law=0, change_gas=7))

    def test_sign_changes_and_order(self):
        d = split(fields(3, 1, -1, 5, -9))
        self.assertEqual(d["interaction"], -12)
        self.assertEqual(d["terms"], dict(remove_cdm=-2, change_law=-2, change_gas=-8))
        self.assertEqual(d["difference"], -12)
        self.assertEqual(d["gas_under_qumond"], -14)

    def test_zero_gap(self):
        d = split(fields(-1, 0, 2, 1, -1))
        self.assertEqual(sum(d["terms"].values()), 0)
        with self.assertRaises(ValueError):
            split(fields(0, 0, 0, float("nan"), 1))

    def test_intersection(self):
        data = {"meshes": {}}
        for n in (256, 512):
            rings = [dict(radius_proper_kpc=float(r), native_amr_resolved=r != 12,
                          parent_resolved=r >= 2048/n, inward_median_m_s2=fields(n, 2, 3, 4, 5))
                     for r in RADII]
            data["meshes"][str(n)] = dict(frames=dict(l=rings, q=rings))
        rows = resolved_rows(data)
        self.assertEqual([r["radius_proper_kpc"] for r in rows], [8., 16.]*2)
        self.assertEqual(rows[0]["changes"]["remove_cdm"], -256)
        rings.reverse()
        with self.assertRaises(AssertionError):
            resolved_rows(data)
