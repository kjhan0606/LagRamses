"""Manufactured cell-centred fields for the 2:1 parent-registration check."""
import struct
from tempfile import TemporaryDirectory
from pathlib import Path
import unittest

import numpy as np
from scipy.fft import rfftn
from scipy.io import FortranFile

from rar_dwarf_parent_ic import BANDS, field_spectrum, new_band_power, shared_modes


def samples(n):
    z, y, x = np.ogrid[:n, :n, :n]
    z, y, x = [(axis + 0.5) / n for axis in (z, y, x)]
    return (np.sin(2*np.pi*(x-2*y+z)) + 0.6*np.cos(2*np.pi*(6*x+y))
            + 0.3*np.sin(2*np.pi*(-11*x+3*z)) + 2)


class ParentModesTest(unittest.TestCase):
    def test_grafic_alignment_and_new_band(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            spectra = []
            for level in (5, 6):
                n = 2**level
                grid = samples(n)
                if level == 6:
                    grid += 0.25*np.cos(2*np.pi*19*(np.arange(n)+0.5)/n)
                directory = root / "ics" / f"level_{level:03}"
                directory.mkdir(parents=True)
                header = struct.pack("<3i9f", n, n, n, 25/.6736/n, 0, 0, 0, .02, .315, .685, 67.36, .0493017)
                with FortranFile(directory / "ic_velcx", "w", header_dtype="<u4") as stream:
                    stream.write_record(np.frombuffer(header, dtype="u1"))
                    for plane in grid:
                        stream.write_record(plane.astype("<f4"))
                spectrum, _ = field_spectrum(root, level, "ic_velcx", 1)
                spectra.append(spectrum)
            bands = shared_modes(*spectra)
            for label in BANDS:
                self.assertLess(bands[label]["relative_l2"], 1e-6)
            self.assertEqual(sum(b["full_mode_count"] for b in bands.values()), 31**3-1)
            power = new_band_power(spectra[1]) * (64**3-33**3)
            self.assertAlmostEqual(power, 0.25**2/2, places=7)

    def test_white_noise_normalization_and_wrong_shift(self):
        n = 32
        # Fixed physical samples scaled by sqrt(cell volume) for orthonormal noise FFTs.
        coarse = rfftn(samples(n), norm="ortho")
        fine_grid = samples(2*n) / np.sqrt(8)
        fine = rfftn(fine_grid, norm="ortho")
        for band in shared_modes(coarse, fine).values():
            self.assertLess(band["relative_l2"], 1e-12)
        shifted = rfftn(np.roll(fine_grid, 1, axis=2), norm="ortho")
        self.assertGreater(shared_modes(coarse, shifted)[BANDS[0]]["relative_l2"], 0.05)
        self.assertAlmostEqual(shared_modes(coarse, fine*2)[BANDS[0]]["power_ratio"], 4)


if __name__ == "__main__":
    unittest.main()
