import unittest
from unittest.mock import patch
from g451_capture_restart import aligned_difference, header


class CaptureRestart(unittest.TestCase):
    def setUp(self):
        self.raw = dict(changed_attributes={}, changed_datasets={
            "particles/identity": {"unequal": 8},
            "hydro/level_1/uold_1": {"scaled": 1.e-10}})
        self.families = {key: dict(fields={"identity": dict(unequal=0),
                                           "mass": dict(unequal=2, scaled=1.e-9)})
                         for key in ("stars", "cloud")}

    def test_header_checks_owned_rank_zero_count(self):
        counts = dict(owned_per_rank=[29, 34, 37, 34], ngrid_current=29)
        with patch("g451_capture_restart.grids", return_value=counts):
            self.assertEqual(header(None), counts)
            for invalid in (0, 101, 134, 34):
                counts["ngrid_current"] = invalid
                with self.assertRaises(ValueError):
                    header(None)

    def test_metadata_and_exact_integers(self):
        self.assertEqual(aligned_difference(self.raw, self.families, 1.e-6), 1.e-9)
        self.raw["changed_attributes"]["header/ngrid_current"] = ["0", "101"]
        with self.assertRaises(ValueError):
            aligned_difference(self.raw, self.families, 1.e-6)
        self.raw["changed_attributes"].clear()
        self.families["stars"]["fields"]["identity"]["unequal"] = 1
        with self.assertRaises(ValueError):
            aligned_difference(self.raw, self.families, 1.e-6)

    def test_structure_and_tolerance(self):
        for path, scaled in (("amr/level_1/xg_1", 1.e-15), ("particles/npart_per_cpu", 0.),
                             ("sinks/msink", 1.1e-6), ("gravity/level_2/f_1", float("nan"))):
            self.raw["changed_datasets"][path] = dict(scaled=scaled)
            with self.assertRaises(ValueError):
                aligned_difference(self.raw, self.families, 1.e-6)
            del self.raw["changed_datasets"][path]
        self.families["cloud"]["fields"]["mass"]["scaled"] = 2.e-6
        with self.assertRaises(ValueError):
            aligned_difference(self.raw, self.families, 1.e-6)
