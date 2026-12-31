"""Check the first L13 wall-time forecast against one-time startup accounting."""
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from g451_l13_continue import estimate, first_step_timing


class L13Continue(unittest.TestCase):
    def test_the_slow_initial_remap_is_charged_once(self):
        with TemporaryDirectory() as folder:
            log = Path(folder) / "rank_0.log"
            log.write_text(" Time elapsed since startup:  840.3  \n"
                           " Time elapsed since last coarse step:  80.20 s  37 mus/pt\n")
            current = first_step_timing(log, 930)
            self.assertAlmostEqual(current["one_time_s"], 849.8)
            with self.assertRaises(ValueError):
                first_step_timing(log, 800)
        reference = dict(elapsed_s=420, coarse_step_s=100)
        predicted = estimate(.01001, .01001, reference, current, .0117, 165, 39_000)
        expected_seconds = 39_000 * 80.2 / 100 + 849.8
        self.assertEqual(predicted["estimated_steps"], 165)
        self.assertAlmostEqual(predicted["estimated_hours"], expected_seconds / 3600)
        self.assertEqual(predicted["requested_hours"], math.ceil(1.5 * expected_seconds / 3600))


if __name__ == "__main__":
    unittest.main()
