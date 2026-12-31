"""Keep the G451 resolution comparison bound to verified executable provenance."""
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from g451_ic_resolution import initial_balance_marker, verify_executables


class ExecutableProvenance(unittest.TestCase):
    def write_run(self, parent, label, contents):
        run = parent / label
        run.mkdir()
        (run / "ramses_final3d").write_bytes(contents)
        digest = hashlib.sha256(contents).hexdigest()
        (run / "inputs.sha256").write_text(f"{digest}  ramses_final3d\n")
        return run

    def test_identical_executables_pass_for_both_models(self):
        with TemporaryDirectory() as folder:
            parent = Path(folder)
            low = self.write_run(parent, "low", b"one executable")
            high = self.write_run(parent, "high", b"one executable")
            for model in ("l", "q"):
                self.assertEqual(verify_executables(model, low, high)["mode"], "identical")

    def test_binary_changes_require_the_audited_qumond_build(self):
        with TemporaryDirectory() as folder:
            parent = Path(folder)
            low = self.write_run(parent, "low", b"original")
            high = self.write_run(parent, "high", b"other")
            with self.assertRaisesRegex(ValueError, "different executables"):
                verify_executables("l", low, high)
            with self.assertRaisesRegex(ValueError, "does not name one verified initialization relink"):
                verify_executables("q", low, high)
            (high / "ramses_final3d").write_bytes(b"not the recorded binary")
            with self.assertRaisesRegex(ValueError, "unrecorded executable"):
                verify_executables("q", low, high)

    def test_balance_marker_must_precede_the_first_evolution_step(self):
        with TemporaryDirectory() as folder:
            run = Path(folder)
            log = run / "rank_0.log"
            log.write_text(" RAR_QUMOND_EVOLVE_BEGIN_V1 0\n RAR_GRAFIC_INIT_BALANCE_V1\n")
            self.assertEqual(initial_balance_marker(run), 0)
            log.write_text(" RAR_GRAFIC_INIT_BALANCE_V1\n RAR_QUMOND_EVOLVE_BEGIN_V1 0\n")
            self.assertEqual(initial_balance_marker(run), 1)
            log.write_text(" RAR_GRAFIC_INIT_BALANCE_V1\n")
            with self.assertRaisesRegex(ValueError, "Missing QUMOND evolution marker"):
                initial_balance_marker(run)


if __name__ == "__main__":
    unittest.main()
