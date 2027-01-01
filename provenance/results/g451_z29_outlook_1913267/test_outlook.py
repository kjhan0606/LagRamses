from datetime import datetime, timedelta
import unittest
from replay import calendar, observed_windows, summarize_steps


class Schedule(unittest.TestCase):
    def test_advance_can_finish_before_the_paired_analysis(self):
        t = datetime.fromisoformat("2027-01-02T10:00:00+09:00")
        first = calendar(t+timedelta(hours=6), t+timedelta(hours=7), t)
        later = calendar(t+timedelta(hours=6), t+timedelta(hours=7), t, 7200)
        self.assertEqual(first["limiting_model"], "q")
        self.assertEqual(first["additional_lcdm_delay_before_it_limits_s"], 3600)
        self.assertEqual(later["limiting_model"], "l")
        self.assertEqual(later["both_by"], (t+timedelta(hours=8)).isoformat())
        self.assertEqual(first["qumond_finish"], later["qumond_finish"])

    def test_separate_constraints(self):
        for limit, cap, fits in [(25,6,True), (24,6,False), (25,4,False)]:
            self.assertEqual(summarize_steps(4,4,limit,cap)["increase_each_by_25_percent"]["fits"], fits)
        self.assertEqual(summarize_steps(4,4,25,6,1)["maximum_steps_at_current_cost"], 6)

    def test_last_window_and_fixed_cost(self):
        rows = [(0,.01,0), (1,.02,2), (2,.04,10)]
        result = observed_windows(rows,"l",{},.04,.08,1,8,5,1)
        self.assertEqual(result["samples"], 2)
        self.assertEqual(result["outside_limits"], 1)
        self.assertEqual(result["longest"]["start"], 1)
        self.assertEqual(result["longest"]["hours"], 9/3600)
