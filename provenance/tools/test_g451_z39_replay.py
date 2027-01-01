"""Exercise the G451 z=39 field comparison with synthetic logs, without MPI."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
import g451_z39_fft_replay as replay


def synthetic_arm(path, variant):
    path.mkdir()
    remap = path.name.startswith("remap_")
    fft = path.name.startswith("shared_")
    label = "REMAP" if variant == "remap" else "FFT"
    main = ["Run completed", "FFTW3 CPU direct Poisson solver enabled",
            "HDF5: streaming restore with saved Hilbert ownership", "STELLAR_SOURCE_RESTART_IDENTITY_PASS"]
    local = []

    def field(step, time, cells):
        count = 2 if remap else 3
        main.append(f"RAR_QUMOND_PUBLICATION_V1 {step} {time} {cells} {count} {count} 1e-10 1e-10 1e-15 0 1")
        local.append(f"RAR_QUMOND_GUESS_SAMPLE_V1 {step} 1 {time} 8 0 0 0 1 0 0 1 0 0")
        local.extend([f"RAR_QUMOND_GMRES_PROFILE_V1 100 {count} 1 0.1 0.2 0.3"] * 2)
        if fft:
            local.append("RAR_QUMOND_FFT_SETUP_V1 1 0.1")

    cells = 48_640_530
    field(779, 0, cells)
    for index in range(3):
        step = index + 779
        start, end = .0425 * index, .0425 * (index + 1)
        field(step, end, cells)
        main.append(f"RAR_QUMOND_EVOLVE_END_V1 {step} {start} {end} 0.0425 1")
        main.append(f"RAR_QUMOND_MPI_REGRID_V1 {step} {end} {cells} {cells + 7}")
        if remap:
            main.append(f"RAR_QUMOND_REGRID_GUESS_V1 {step} {end}")
            main.append(f"RAR_QUMOND_REGRID_GAS_HISTORY_V1 {step} {end}")
            if index:
                main.append(f"RAR_QUMOND_REGRID_SECANT_V1 {step} {end} {start} 1")
        cells += 7
        field(step, end, cells)
        field(step, end, cells)
        row = np.zeros(34)
        row[[0, 1, 2, 3, 7, 21, 22]] = [step, .0251, 19, 1, 1, 1, cells]
        main.append("RAR_GLOBAL_INVENTORY_V1\nafter_native_birth " + " ".join(map(str, row)))
        main.append(f"Time elapsed since last coarse step: {8 if remap or fft else 10} s")
    for rank in range(64):
        lines = [f"G451_{label}_CPU_PLACEMENT_V1 host {rank} {rank}"] + local
        (path / f"rank_{rank}.log").write_text("\n".join(lines + (main if rank == 0 else [])))
    (path / "timing.txt").write_text("40\n")


class ReplayTest(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        for name in ("reference_first", "remap_first", "remap_second", "reference_second"):
            synthetic_arm(self.root / name, "remap")
        indices = np.unravel_index(np.arange(2015), (256, 256, 256))
        read = patch.object(replay.np, "genfromtxt", return_value=dict(zip(("ix", "iy", "iz"), indices)))
        read.start()
        self.addCleanup(read.stop)
        self.log = self.root / "remap_first/rank_0.log"

    def test_expected_regrids_and_iterations(self):
        result = replay.comparison(self.root, "remap")
        self.assertEqual(result["arms"]["remap_first"]["used_increments"], 2)
        self.assertEqual(result["arms"]["remap_first"]["linear_iterations"], 40)
        self.assertEqual(result["warm_step_speedup_per_order"], [1.25, 1.25])

    def test_original_fft_comparison(self):
        for name in ("shared_first", "shared_second"):
            synthetic_arm(self.root / name, "shared")
        self.assertEqual(replay.comparison(self.root)["warm_step_median_speedup"], 1.25)

    def test_sparse_exchange(self):
        for name in ("reference_first", "sparse_first", "sparse_second", "reference_second"):
            active = name.startswith("sparse_")
            root = self.root / name
            if active:
                synthetic_arm(root, "sparse")
            (root / "runtime.txt").write_text(f"RAR_QUMOND_SPARSE_FFT={int(active)}\n")
            if active:
                for rank in range(64):
                    with (root / f"rank_{rank}.log").open("a") as stream:
                        stream.write("\nRAR_QUMOND_SPARSE_FFT_V1 256 262144 262144 262144\n" * 20)
        result = replay.comparison(self.root, "sparse")
        self.assertEqual(result["arms"]["sparse_second"]["fraction_of_full_return"], [1/64]*20)
        log = self.root / "sparse_second/rank_13.log"
        log.write_text(log.read_text().replace("262144", "262145", 1))
        with self.assertRaisesRegex(ValueError, "unbalanced"):
            replay.comparison(self.root, "sparse")

    def test_missing_and_unexpected_routes(self):
        with self.assertRaisesRegex(ValueError, "missing"):
            replay.route_summary([np.zeros((0, 4))]*64, 20, True)
        with self.assertRaisesRegex(ValueError, "control"):
            replay.route_summary([np.ones((1, 4))], 20, False)

    def test_no_silent_fallback(self):
        self.log.write_text(self.log.read_text().replace("RAR_QUMOND_REGRID_SECANT_V1", "DISABLED"))
        with self.assertRaisesRegex(ValueError, "saved gas increment"):
            replay.arm(self.log.parent)

    def test_wrong_history(self):
        self.log.write_text(self.log.read_text().replace("REGRID_SECANT_V1 780", "REGRID_SECANT_V1 781"))
        with self.assertRaises(AssertionError):
            replay.arm(self.log.parent)

    def test_reference_cannot_remap(self):
        log = self.root / "reference_first/rank_0.log"
        log.write_text(log.read_text() + "\nRAR_QUMOND_REGRID_GUESS_V1 779 0.0425")
        with self.assertRaisesRegex(ValueError, "control"):
            replay.arm(log.parent)

    def test_wrong_affinity(self):
        self.log.write_text(self.log.read_text().replace("host 0 0", "host 0 1"))
        with self.assertRaisesRegex(ValueError, "CPU placement"):
            replay.comparison(self.root, "remap")

    def test_short_lived_local_error(self):
        fields = np.array([[779, 0], [780, .0425]])
        sample = np.ones((4, 13))
        sample[:, [0, 2]] = np.repeat(fields, 2, axis=0)
        trial = sample.copy()
        trial[-1, 7] += 1.1e-7
        with self.assertRaisesRegex(ValueError, "zoom field mismatch"):
            replay.epoch_errors(sample, trial, np.array([False, True, False, True]), fields)

    def test_nonconverged_field(self):
        self.log.write_text(self.log.read_text().replace("1e-10", "1e-8", 1))
        with self.assertRaisesRegex(ValueError, "gravity solve"):
            replay.arm(self.log.parent)


if __name__ == "__main__":
    unittest.main()
