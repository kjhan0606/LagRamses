"""Classify projected kinematics independently of gravity or intrinsic streaming."""
import csv
import sys

import numpy as np

sys.path.insert(0, ".")
from native import frame, write
from projection import maps


def measure(bins, f, flux, full, rot):
    def add(a):
        return np.bincount(bins, weights=a, minlength=20)

    def ratio(a, b):
        return np.divide(a, b, out=np.zeros_like(a), where=b > 0)

    brightness = add(flux)
    assert brightness.sum() > 0 and np.min(flux) >= 0
    share = brightness / brightness.sum()
    side = ratio(add(flux * (f > 0)), brightness)
    den = add(flux * f**2)
    use = (share >= .01) & (side >= .2) & (side <= .8) & (den > 0)
    fit = ratio(add(full * f), den)
    control = ratio(add(rot * f), den)
    # One receding side for the entire map, even when inner gas counterrotates.
    weights = brightness * use
    sign = -1 if weights @ fit < 0 else 1
    model = f * fit[bins]
    err = ratio(full, flux) - model
    power = add(flux * model**2)[use].sum()
    frac = weights[sign * fit > 0].sum() / weights.sum() if use.any() else 0.
    residual = np.sqrt(add(flux * err**2)[use].sum() / power) if power > 0 else np.inf
    passing = use.sum() >= 10 and frac >= .9
    info = dict(covered=use.sum(), direction=sign, coherence=frac, residual=residual,
                regular=int(passing and residual <= .20),
                strict=int(passing and residual <= .10), loose=int(passing and residual <= .30))
    return info, share, side, use, fit, control


# Exactly circular fields, a reversed receding side, missing flux and radial motion.
bins = np.repeat(np.arange(20), 4)
f = np.tile([.6, .6, -.6, -.6], 20)
flux = np.ones_like(f)
for direction in (1, -1):
    vel = 60 * f * direction
    info = measure(bins, f, flux, vel, vel)[0]
    assert info["strict"] and info["direction"] == direction
    assert not measure(bins, f, flux, vel + np.tile([15, -15], 40), vel)[0]["loose"]
    assert not measure(bins, f, flux, np.where(bins < 4, -vel, vel), vel)[0]["regular"]
    one = flux * (f > 0)
    assert not measure(bins, f, one, vel * one, vel * one)[0]["regular"]

catalog, rings = [], []
for halo in ("m11i", "m11e", "m11h", "m11d", "m11b"):
    with np.load(halo + "_native.npz", allow_pickle=False) as src:
        gas = src["gas"]
    normal = frame(gas, 10.)
    for angle in range(0, 360, 45):
        for pixel in (.05, .1):
            for beam, *args in maps(gas, normal, np.deg2rad(angle), np.pi / 3, pixel):
                info, share, side, use, fit, rot = measure(*args)
                key = dict(halo=halo, angle=angle, pixel=pixel, beam=beam)
                catalog.append(dict(**key, **info))
                for j in range(20):
                    rings.append(dict(**key, R=.75 + j / 2, fraction=share[j], side=side[j],
                                      covered=int(use[j]), fit=fit[j], azimuthal=rot[j]))
    print(halo, "maps complete", flush=True)
assert len(catalog) == 240 and len(rings) == 4800
write("catalog", catalog)
write("projected", rings)

# Check every unflipped coefficient against the original two pilot galaxies.
def index(row):
    return (row["halo"], int(row["angle"]), float(row["pixel"]), float(row["beam"]), float(row["R"]))


lookup = {index(r): (r["fit"], r["azimuthal"]) for r in rings}
assert len(lookup) == len(rings)
with open("pilot.csv") as stream:
    old = list(csv.DictReader(stream))
assert len(set(map(index, old))) == len(old) == 1920
np.testing.assert_allclose([lookup[index(r)] for r in old],
                           [[float(r["vlos_fit"]), float(r["vphi_only"])] for r in old],
                           rtol=1.e-10, atol=1.e-9)
print("FIRE_REGULARITY_VERIFIED")
