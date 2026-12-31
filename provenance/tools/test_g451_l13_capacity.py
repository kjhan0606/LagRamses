"""Test the measured remedy for the G451 L13 refinement capacity failure."""
import unittest

from g451_l13_capacity import adapt_namelist, recover
from g451_l13_continue import l13_layout


ORIGINAL = dict(target="g451", initial_ic_levels=[8, 13], initial_lcdm_hierarchy={"octs": 39303563},
                reader_capacity={"l": {"ngridtot": 49129454, "nparttot": 343906178},
                                 "q": {"ngridtot": 49129454, "nparttot": 4194304}})


class L13Capacity(unittest.TestCase):
    def test_use_worst_rank_and_block_rounding(self):
        records = [(3, 1920745, 1535296), (29, 2384791, 1535296)]
        capacity, memory = recover(ORIGINAL, records, "1914078", "1914117")
        self.assertEqual(capacity["reader_capacity"]["l"]["ngridtot"], 95391744)
        self.assertEqual(capacity["reader_capacity"]["l"]["nparttot"], 763133952)
        self.assertEqual(capacity["reader_capacity"]["q"]["nparttot"], 4194304)
        self.assertEqual(ORIGINAL["reader_capacity"]["l"]["ngridtot"], 49129454)
        self.assertEqual(l13_layout(capacity, "l"), (32, 25))
        self.assertEqual(l13_layout(capacity, "q"), (64, 24))
        for row in memory.values():
            self.assertGreater(row["fixed_capacity_allowance_gib"], 0)
            self.assertGreaterEqual(row["requested_gib"], row["minimum_gib_with_headroom"])
        text = " ngridtot=49129454\n nparttot=4194304\n ngridmax_auto=.false.\n"
        deck = adapt_namelist(text, ORIGINAL["reader_capacity"]["q"], capacity["reader_capacity"]["q"])
        self.assertEqual(deck, text.replace("49129454", "95391744"))

    def test_reject_an_unrelated_capacity_failure(self):
        for records in ([], [(1, 2384791, 1535297)], [(33, 2384791, 1535296)]):
            with self.subTest(records=records), self.assertRaisesRegex(ValueError, "capacity failure"):
                recover(ORIGINAL, records, "1914078", "1914117")


if __name__ == "__main__":
    unittest.main()
