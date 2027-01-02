import math
from g451_z29_status import WRITERS
import unittest

from g451_continuation_cost import SCALE, clock, projection, rates, storage


class Cost(unittest.TestCase):
    def setUp(self):
        self.rows = [dict(step=100+i, a=.028*math.exp(i*.001), run_s=80.*(1+i)) for i in range(14)]

    def test_short_output_and_extra_update(self):
        rows = self.rows+[dict(step=114, a=SCALE, run_s=1200.),
                          dict(step=115, a=SCALE+.001, run_s=1300.)]
        rate = clock("l", rows, {"step":114})
        self.assertEqual(rate[4]["step_s"], 80.)
        result = projection("l", rate, 200., 2., 10)
        self.assertEqual(result["estimated_steps"], {4:183, 12:183})
        self.assertAlmostEqual(result["estimated_hours"][4], (182*80+200)/3600)
        self.assertTrue(result["projected_memory_ok"])

    def test_expansion_is_charged_once_at_restart(self):
        rate = clock("l", self.rows, None)
        for m, requested in (("l",10), ("q",6)):
            peak = requested/1.25
            small = projection(m,rate,200.,peak,requested)
            large = projection(m,rate,200.,peak,requested,expanded=True)
            self.assertEqual(large["estimated_hours"], small["estimated_hours"])
            self.assertEqual(large["workspace_gib_per_rank"]*1024, 15.5625+(240 if m=="q" else 0))
            self.assertTrue(small["projected_memory_ok"])
            self.assertFalse(large["projected_memory_ok"])
            self.assertLess(large["additional_peak_before_memory_limit_gib"], 0.)

    def test_pending_is_only_a_proxy(self):
        prev = dict(windows={str(k):dict(step_s=120., advance=.0425) for k in (4, 12)})
        label, value = rates("q", dict(state="PENDING"), prev, [])
        self.assertEqual(label, "previous_z39")
        self.assertFalse(projection("q", value, 280., 5., 6)["projected_memory_ok"])

    def test_live_rates_on_native_integer_windows(self):
        live = dict(state="RUNNING", phase="evolving", deck_sha256=WRITERS["q"][-1],
                    latest=self.rows[-1],
                    windows={k:dict(step_margin=3, minimum_wall_margin_s=90.) for k in (4,12)})
        label, rates_now = rates("q", live, {}, self.rows)
        self.assertEqual(label, "live_z29")
        self.assertEqual(rates_now[12]["step_s"], 80.)
        live["windows"][4]["minimum_wall_margin_s"] = -1.
        with self.assertRaisesRegex(ValueError, "at risk"):
            rates("q", live, {}, self.rows)

    def test_dont_extrapolate_an_invalid_writer(self):
        for state in ("COMPLETED", "FAILED", "CANCELLED", "RUNNING"):
            with self.assertRaises(ValueError):
                rates("q", dict(state=state), {}, [])
        for rows in (self.rows[:12], self.rows[:6]+self.rows[7:]):
            with self.assertRaises(ValueError):
                clock("l", rows, None)
        with self.assertRaises(ValueError):
            clock("q", self.rows, {"step":113})

    def test_storage_strict_minimum(self):
        inputs = {"l": dict(bytes=100, source="z39"), "q":dict(bytes=200, source="z29")}
        boundary = 2*300 + 8*1024**3
        self.assertFalse(storage(inputs, boundary)["enough_space_at_current_sizes"])
        self.assertTrue(storage(inputs, boundary+1)["enough_space_at_current_sizes"])

    def test_memory_wall_and_step_limits(self):
        for cost, advance in [(1000., .001), (10., .0001)]:
            rate = {n:dict(step_s=cost, advance=advance) for n in (4,12)}
            r = projection("l", rate, 200., 8., 10)
            self.assertTrue(r["projected_memory_ok"])
            self.assertFalse(r["projected_time_and_step_limits_ok"])


if __name__ == "__main__":
    unittest.main()
