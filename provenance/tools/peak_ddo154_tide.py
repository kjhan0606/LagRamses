"""Controlled static DDO 154 force tests. All distances in kpc unless indicated."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

KPC = 3.0856775814913673e21  # cm
c = json.loads(Path("source_contract.json").read_text())
D = c["unit_density_g_cm3"]
T = (6.6743e-8 * D)**-.5
assert c["stellar_mass_to_light"] == .5
np.testing.assert_allclose(c["unit_length_cm"], 64*KPC)


def prepare(level, box):
    # Same 15.625 pc quadrature for every leaf and every box.
    x = (np.arange(1024) + .5)/4096
    radius = np.hypot(x[:, None], x[None, :])
    star, gas = [np.loadtxt(f, skiprows=1) for f in ("star_profile_code.dat", "hi_profile_code.dat")]
    lo, hi = c["gas_taper_start_code"], c["gas_taper_end_code"]
    assert max(hi, star[-1, 0]) <= .25
    scale = box/64
    sigma = np.stack((np.interp(radius, *star.T, right=0),
                      np.interp(radius, *gas.T)*np.clip((hi-radius)/(hi-lo), 0, 1)))/scale
    hs = np.array([c["star_exp_scaleheight_code"], c["gas_exp_scaleheight_code"]])/scale
    mass = 4*sigma.sum(axis=(1, 2))*(.015625/box)**2 * (-np.expm1(-.5/hs))
    length = box*KPC
    np.testing.assert_allclose(mass*(D*length**3/1.98847e33),
                               [c["stellar_mass_msun"], c["gas_mass_msun_including_helium"]], rtol=.005)
    np.savetxt("source.txt", [[length, T, D, *hs, *mass]])
    with open("surface.bin", "xb") as stream:
        for lev in range(4, level+1):
            n = 2**(lev-1)
            q = int(box / 2**lev / .015625)
            w = np.zeros((2, n, n))
            if q <= 1024:
                b = 1024//q
                w[:, :b, :b] = sigma.reshape(2, b, q, b, q).mean(axis=(2, 4))
            else:
                w[:, 0, 0] = sigma.sum(axis=(1, 2))/q**2
            w.transpose(0, 2, 1).astype("<f8").tofile(stream)


if __name__ == "__main__":
    prepare(int(sys.argv[1]), int(sys.argv[2]))
