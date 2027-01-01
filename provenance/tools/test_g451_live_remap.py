"""Small parser checks for the QUMOND regrid replay."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from g451_live_remap import compare, error, ledger, table


def make_logs(trial):
    data = ["RAR_QUMOND_PUBLICATION_V1 0 0 1 4 4 1e-10 2e-10 1e-15 0 1"]
    for step in range(8):
        data.append(f"RAR_QUMOND_EVOLVE_END_V1 {step} 0 1 .05 1")
        if step in (2, 3):
            data.append(f"RAR_SEQUENTIAL_SEED_V1 {step} {step-2} {step-1} {step-1} 1e-6")
        if step in (0, 1, 4):
            data.append(f"RAR_QUMOND_MPI_REGRID_V1 {step} 1 1 1")
            if trial:
                data.append(f"RAR_QUMOND_REGRID_GUESS_V1 {step} 1")
        data.extend([f"RAR_QUMOND_PUBLICATION_V1 {step} 1 1 4 4 1e-10 2e-10 1e-15 0 1"]
                    * (3 if step in (0, 1, 4) else 2))
    data.extend(["RAR_STELLAR_COMMIT_V1", "RAR_AGN_COMMIT_V1", "RAR_NATIVE_SINK_ACCRETION_V1"])
    data.extend(["RAR_STELLAR_BIRTH_V1 0 1 2 3 4 5 6 7 8 9 10 11 12"] * 65)
    return ["\n".join(data), "", "", ""]


class Remap(unittest.TestCase):
    def test_no_increment_after_birth(self):
        logs = make_logs(True)
        self.assertEqual(ledger(logs, True)[4]["predictions"], 3)
        logs[3] += "RAR_QUMOND_REGRID_SECANT_V1 2 3 4 5"
        with self.assertRaisesRegex(ValueError, "Pre-birth"):
            ledger(logs, True)

    def test_volume_and_peak(self):
        a = np.array([[1., 0.], [1., 0.]])
        b = np.array([[1., 0.], [1., 1.]])
        self.assertEqual(error(a, b, [3, 1]), [.5, 1.])

    def test_exponent(self):
        with TemporaryDirectory() as d:
            f = Path(d)/"test.tsv"
            f.write_text("# time\n12 -3.2-105\n")
            np.testing.assert_array_equal(table(f, 2), [[12, -3.2e-105]])

    def test_complete_pair_and_changed_sink(self):
        with TemporaryDirectory() as d:
            base = Path(d)
            for i, arm in enumerate(("reference", "remap")):
                folder = base/arm
                folder.mkdir()
                for r, log in enumerate(make_logs(i)):
                    (folder/f"rank_{r}.log").write_text(log)
                leaf = "1 1 .5 .5 .5 1 1 2 3 4 5 6 7\n"
                for j in range(20):
                    for r in range(1, 5):
                        (folder/f"composite_epoch_{j:05d}_rank{r:05d}_leaf.tsv").write_text(leaf if r==1 else "")
                        (folder/f"particles_epoch_{j:05d}_rank{r:05d}.tsv").write_text(leaf*65 if r==1 else "")
                    (folder/f"sinks_epoch_{j:05d}.tsv").write_text(leaf*2)
                for j in (0, 1, 4):
                    for side in ("before", "after"):
                        for r in range(1, 5):
                            (folder/f"gas_regrid_{j:05d}_{side}_rank{r:05d}.tsv").write_text(
                                " ".join(["1"]*23)+"\n" if r==1 else "")
            report, files = compare(base)
            self.assertEqual(len(set(files)), 408)
            self.assertEqual(report["max_cell_force_relative_l2"], 0.)
            self.assertFalse(report["review_required"])
            (folder/"sinks_epoch_00018.tsv").write_text(leaf.replace(".5 1 1 2", ".51 1 1 2")*2)
            self.assertTrue(compare(base)[0]["review_required"])
            (folder/"sinks_epoch_00018.tsv").write_text(leaf.replace("1 1 ", "1 9 ")*2)
            with self.assertRaises(AssertionError):
                compare(base)
