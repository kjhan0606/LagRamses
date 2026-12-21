"""Compare low-order Fourier modes of the registered periodic G434 initial grids."""
import configparser
import csv
import itertools
import sys
from pathlib import Path

import numpy as np

from lcdm_g434_trace_density import grid


def modes(seed, branch, waves):
    folder = seed / branch
    config = configparser.ConfigParser()
    config.read(folder / "music.conf")
    transfer = np.loadtxt(config["cosmology"]["transfer_file"])
    omega = config.getfloat("cosmology", "Omega_m")
    box = config.getfloat("setup", "boxlength")
    k = 2 * np.pi * np.linalg.norm(waves, axis=1) / box
    assert np.all(np.diff(transfer[:, 0]) > 0)
    assert transfer[0, 0] < k.min() and transfer[-1, 0] > k.max()
    # GRAFIC arrays have z,y,x axes. Keep one representative of each conjugate pair.
    def coefficients(name):
        field, origin = grid(folder/"ics/level_008"/name, 99, 8, omega_m=omega)
        assert field.shape == (256, 256, 256) and np.all(origin == 0)
        fft = np.fft.rfftn(field.astype(np.float64))
        return fft[waves[:, 2] % 256, waves[:, 1] % 256, waves[:, 0]] / field.size

    density = coefficients("ic_deltab")
    # -div(v) convention, up to the positive comoving wave number.
    convergence = -1j * sum(coefficients("ic_velb"+axis)*waves[:, i]
                            for i, axis in enumerate("xyz")) / np.linalg.norm(waves, axis=1)
    # Only compare signs where the tabulated values bracketing the mode agree.
    upper = np.searchsorted(transfer[:, 0], k)
    def sign(column):
        lo, hi = np.sign(transfer[upper-1, column]), np.sign(transfer[upper, column])
        return np.where(lo == hi, lo, 0)

    return k, (density, convergence), (sign(2), sign(11))


def main(seed):
    vectors = [v for v in itertools.product(range(-5, 6), repeat=3)
               if 0 < sum(i*i for i in v) <= 25 and next(i for i in v if i) > 0]
    waves = np.asarray(vectors)
    shells = np.sum(waves**2, axis=1)
    kl, left, sign_l = modes(seed, "l", waves)
    kq, right, sign_q = modes(seed, "q", waves)
    np.testing.assert_array_equal(kl, kq)
    writer = csv.writer(sys.stdout)
    writer.writerow(["field", "n_squared", "k_h_per_Mpc", "independent_modes",
                     "signed_coherence", "rms_Q_over_L", "transfer_sign_product"])
    for j, name in enumerate(("baryon_density", "longitudinal_baryon_velocity")):
        for shell in np.unique(shells):
            use = shells == shell
            a, b = left[j][use], right[j][use]
            aa, bb = np.vdot(a, a).real, np.vdot(b, b).real
            assert aa > 0 and bb > 0
            coherence = np.vdot(a, b).real / np.sqrt(aa*bb)
            assert np.isfinite(coherence) and abs(coherence) < 1 + 1e-10
            products = np.unique((sign_l[j]*sign_q[j])[use])
            assert len(products) == 1
            writer.writerow([name, shell, kl[use][0], use.sum(), coherence,
                             np.sqrt(bb/aa), int(products[0])])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
