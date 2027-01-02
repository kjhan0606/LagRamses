import unittest

from g451_qdirect_capture import group_checks, unchanged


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

    def test_capture_groups(self):
        row = " RAR_QUMOND_CAPTURE_GROUPS_V1 "
        group_checks("", "guarded")
        group_checks(row + "4 2 1", "forced")
        separated = "\n".join(row + f"{i} 2 2" for i in range(4, 8))
        group_checks(separated, "promoted")
        for case, text in (("forced", row + "4 2 2"), ("promoted", separated.splitlines()[0]),
                           ("promoted", separated.replace("6 2 2", "6 2 1")), ("original", separated)):
            with self.subTest(case=case), self.assertRaises(AssertionError):
                group_checks(text, case)
