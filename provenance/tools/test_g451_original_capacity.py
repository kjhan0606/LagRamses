import unittest

from g451_original_capacity import accretion_windows


class Windows(unittest.TestCase):
    def test_mixed_lcdm_pass(self):
        rows = [[],[["4","1"],["4","2"],["5","3"]]]
        report = accretion_windows(rows,rows,"l",4,5)
        self.assertEqual(report["saved"]["control"],2)
        self.assertEqual(report["after_output"]["expanded"],1)

    def test_terminal_mismatch_is_classified_and_still_fails(self):
        a = [[["4","1"],["5","2"]]]
        b = [[["4","1"],["5","2.00000000001"]]]
        with self.assertRaisesRegex(ValueError, 'after_output.*"exact": false.*saved.*"exact": true'):
            accretion_windows(a,b,"l",4,5)

    def test_saved_mismatch_on_one_rank(self):
        a = [[["4","1"]],[]]
        b = [[],[["4","1"]]]
        with self.assertRaisesRegex(ValueError, 'saved.*"exact": false'):
            accretion_windows(a,b,"l",4,5)

    def test_qumond_last_completed_step(self):
        rows = [[[str(i),"1"] for i in range(4,8)]]
        self.assertEqual(accretion_windows(rows,rows,"q",4,8)["saved"]["expanded"],4)
        rows[0].append(["8","1"])
        with self.assertRaisesRegex(ValueError, "Unexpected q"):
            accretion_windows(rows,rows,"q",4,8)

    def test_missing_or_unordered_input(self):
        for steps in ([],[5],[3,4],[4,6],[4,5,4]):
            rows = [[[str(step)] for step in steps]]
            with self.assertRaises(ValueError):
                accretion_windows(rows,rows,"l",4,5)
        with self.assertRaises(ValueError):
            accretion_windows([[]],[[],[]],"l",4,5)
