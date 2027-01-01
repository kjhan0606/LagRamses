import unittest

from g451_capacity_continuation import event_comparison


def rows(step, value="1.0"):
    return [str(step), "2", "3", "4", "5", "6", "7", value]


class AccretionWindowTests(unittest.TestCase):
    def test_tail(self):
        a, b = [[rows(5), rows(6)]], [[rows(5), rows(6, "1.000000000000001")]]
        result = event_comparison(a, b, "l", 5, 6)
        self.assertTrue(result["saved"]["exact"])
        self.assertFalse(result["after_output"]["exact"])
        self.assertEqual(result["after_output"]["changed_columns"], [8])

    def test_missing_event(self):
        a, b = [[rows(8), rows(9)]], [[rows(8)]]
        self.assertFalse(event_comparison(a, b, "q", 8, 10)["saved"]["aligned"])

    def test_unmatched_id(self):
        a, b = rows(5), rows(5)
        b[2] = "6"
        result = event_comparison([[a]], [[b]], "l", 5, 6)
        self.assertFalse(result["saved"]["aligned"])

    def test_qumond_ends_before_dump(self):
        a = [[rows(8), rows(9)]]
        self.assertTrue(event_comparison(a, a, "q", 8, 10)["saved"]["exact"])
        with self.assertRaises(ValueError):
            event_comparison(a, a, "q", 8, 9)

    def test_empty_interval(self):
        with self.assertRaises(ValueError):
            event_comparison([[]], [[]], "l", 5, 6)
