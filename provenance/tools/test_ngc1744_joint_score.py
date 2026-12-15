import unittest
import numpy as np

from ngc1744_joint_score import margin, optimize, test_score as apply_score


class JointScore(unittest.TestCase):
    def setUp(self):
        self.samples = np.zeros((24, 3, 2, 2))
        self.samples[:, :, 1] = 20.
        self.samples[:, 0, 0] = [4., 2.]
        self.samples[:, 2, 0] = [4., 0.]
        self.r = np.eye(2)
        self.reference = margin(self.samples[:, 0, 0], self.samples[:, 1, 0], self.r)

    def run_joint(self):
        return optimize(self.samples, self.r, self.reference)

    def test_competitor_closes_first_gap(self):
        result = self.run_joint()
        self.assertEqual(result["original"]["status"], "abstain")
        self.assertEqual(result["baseline"]["status"], "preserved")
        self.assertAlmostEqual(result["joint"]["gap_lower_kms"], 1.)
        self.assertAlmostEqual(result["baseline"]["signed_error_limit_kms"], .5)
        self.samples[3, 2, 0] = [4., 2.]
        self.assertEqual(self.run_joint()["joint"]["status"], "abstain")

    def test_preserve_support_and_sign(self):
        w = np.array([0., .5])
        self.samples[0, 2, 1] = -5.
        self.assertEqual(apply_score(self.samples, w, .5)["status"], "abstain")
        self.samples[0, 2, 0, 0] = np.nan
        self.assertEqual(apply_score(self.samples, w, .5)["status"], "missing_projection")
        with self.assertRaises(ValueError):
            self.run_joint()

    def test_replay(self):
        self.reference["qumond_above_kms"] += .01
        with self.assertRaises(AssertionError):
            self.run_joint()


if __name__ == "__main__":
    unittest.main()
