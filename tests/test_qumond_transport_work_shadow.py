"""Check that a native failure remains a failure while its log is recoverable."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

PATH = Path(__file__).resolve().parents[1] / 'provenance/tools/qumond_transport_work_shadow.py'
SPEC = importlib.util.spec_from_file_location('qumond_work_shadow', PATH)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)
CANCEL = 'slurmstepd-node01: error: *** STEP 123.0 ON node01 CANCELLED AT 2026-12-17T16:38:17 ***\n'
NATIVE = 'nonpositive raw evolving gas internal energy\napplication called MPI_Abort(MPI_COMM_WORLD, 1)\n'


class WorkShadowFailureTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        for index in range(16):
            (self.root / f'rank_{index}.log').write_text(
                f'RAR_QUMOND_WORK_SHADOW_V1 0 8 {index + 1} 0 0 0 0 0 1 1 1 0.1 0.1 0.1 1\n'
            )

    def append(self, rank, text):
        with (self.root / f'rank_{rank}.log').open('a') as f:
            f.write(text)

    def test_native_abort_with_scheduler_cancellation_is_measured_failure(self):
        self.append(6, NATIVE)
        self.append(0, CANCEL)
        result = MODULE.measure(self.root, 'replay', 137, 0, 1)
        self.assertEqual(result['status'], 'native_negative_energy_reproduced')
        self.assertEqual(result['native_exit_code'], 137)
        self.assertTrue(result['mpi_abort_observed'])
        self.assertEqual(result['scheduler_cancellations'], [CANCEL.strip()])

    def test_cancellation_without_native_abort_is_rejected(self):
        self.append(0, CANCEL)
        with self.assertRaisesRegex(ValueError, 'unrelated numerical failure'):
            MODULE.measure(self.root, 'replay', 137, 0, 1)

    def test_other_error_is_not_hidden_by_native_abort(self):
        self.append(6, NATIVE)
        self.append(0, CANCEL + 'ERROR: corrupted field\n')
        with self.assertRaisesRegex(ValueError, 'unrelated numerical failure'):
            MODULE.measure(self.root, 'replay', 137, 0, 1)

    def test_cancelled_gate_is_rejected_even_with_native_abort(self):
        self.append(6, NATIVE)
        self.append(0, CANCEL)
        with self.assertRaisesRegex(ValueError, 'unrelated numerical failure'):
            MODULE.measure(self.root, 'gate', 137, 0, 1)


if __name__ == '__main__':
    unittest.main()
