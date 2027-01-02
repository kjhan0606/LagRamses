import unittest

from g451_qdirect_capture import unchanged


class TestProductionReader(unittest.TestCase):
    def test_only_declared_changes(self):
        raw = dict(changed_attributes={"header/ngrid_current": ["101", "44"]}, changed_datasets={})
        unchanged(raw, False)
        raw["changed_attributes"]["header/qumond_source_mode"] = ["127", "255"]
        unchanged(raw, True)
        with self.assertRaises(ValueError):
            unchanged(raw, False)
        raw["changed_attributes"]["header/qumond_source_generation"] = ["8", "7"]
        with self.assertRaises(ValueError):
            unchanged(raw, True)

    def test_no_field_changes(self):
        for key in ("gravity/f", "hydro/rho", "sinks/msink", "particles/identity", "amr/level"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                unchanged(dict(changed_attributes={}, changed_datasets={key: {"unequal": 1}}), True)
