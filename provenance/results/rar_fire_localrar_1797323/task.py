"""Project the full m11b field and two local laws through the same FIRE-2 gas."""
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0, ".")
import observation as obs
import pairs
from native import SI, write
from photo import force, radii

# Apply the local laws to the azimuthally averaged inward acceleration.
# Both use the same scale as the field solver. Do not fit a0 to velocities.
g = np.array([float(t["bar"]) for t in force])
assert np.all(g > 0.)
a0 = 1.2e-10
local = g*(.5+np.sqrt(.25+a0/g))
emp = g/(-np.expm1(-np.sqrt(g/a0)))
speed = np.vstack([obs.speeds, np.pad(
                      np.sqrt(np.array([local, emp])*radii[1:]/SI), ((0, 0), (1, 0)))])
assert speed.shape == (4, 161)
# Extend both the particle-level injection and map-level forward prediction.
obs.speeds = pairs.speeds = speed
names = ("total", "Q", "local", "empirical")
outer = pairs.a >= 5.
a, b = pairs.a[outer], pairs.b[outer]
assert sorted(zip(a, b)) == [(7.75, 9.75), (7.75, 10.25), (8.25, 10.25)]
ia, ib = np.searchsorted(radii, [a, b])
np.testing.assert_array_equal(radii[[ia, ib]], [a, b])
rows = []
for name, v in zip(names, speed):
    for i, j in zip(ia, ib):
        d = np.log10((v[j]/v[i])**2*radii[i]/radii[j])
        rows.append(dict(model=name, inner=radii[i], outer=radii[j], vi=v[i], vo=v[j],
                         bar_dex=np.log10(g[j-1]/g[i-1]), dex=d,
                         dv_normalized_to_Q=speed[1, j]-v[j]*speed[1, i]/v[i]))
write("intrinsic", rows)
with np.load("raw.npz", allow_pickle=False) as old:
    prior = old["cube"]
    clean = old["clean"]
    angles = old["angles"]
    for key, arr in (("inner", pairs.a), ("outer", pairs.b), ("snrs", obs.snrs), ("angles", np.arange(0, 360, 45))):
        np.testing.assert_array_equal(old[key], arr)
with np.load("m11b_native.npz", allow_pickle=False) as data:
    gas = data["gas"]


def project(args):
    bi, ai = args
    angle, beam = int(angles[ai]), 1+bi
    blur, norm, _ = obs.kernel(beam)
    sigma = beam/2.354820045
    with np.load("maps.npz", allow_pickle=False) as maps:
        flux, moment = maps["view_%d_%d" % (angle, beam)]
    signals = obs.controls(gas, angle, beam, flux, moment, blur)
    base = pairs.measure(flux, signals, blur, obs.inclination(flux, sigma))
    # Rows: native gas, four injected circular models, four predictions from the map.
    prev = [0, 1, 2, 5, 6]
    np.testing.assert_allclose(base[prev], clean[bi, ai], atol=1.e-10, rtol=0)
    cube = np.full((len(obs.snrs), obs.trials, 9, len(pairs.a)), np.nan)
    rng = np.random.default_rng(401900+angle+1000*beam)
    for j in range(obs.trials):
        z, t = blur(rng.standard_normal((2, obs.n, obs.n)))/norm
        for k, snr in enumerate(obs.snrs):
            ref = pairs.reference[beam, angle, j, snr]
            if ref["status"] != "ok":
                continue
            noise = flux.max()/snr
            bright = flux+noise*z
            geometry = obs.inclination(bright, sigma)
            np.testing.assert_allclose(geometry, [float(ref[u]) for u in ("inc", "pa")], atol=1.e-10)
            cube[k, j] = pairs.measure(bright, signals+obs.line_scale*noise*t, blur, geometry)
    np.testing.assert_allclose(cube[:, :, prev], prior[bi, ai], atol=1.e-10, rtol=0)
    print("replayed", beam, angle, flush=True)
    return cube[..., outer], base[:, outer]


with ThreadPoolExecutor(max_workers=4) as pool:
    results = list(pool.map(project, np.ndindex(2, 8)))
cube = np.stack([p[0] for p in results]).reshape(2, 8, len(obs.snrs), obs.trials, 9, 3)
base = np.stack([p[1] for p in results]).reshape(2, 8, 9, 3)
np.savez_compressed("local.npz", cube=cube, base=base, a=a, b=b, angles=angles, snrs=obs.snrs)
write("clean", [dict(beam=i+1, angle=angles[j], source=(("gas",)+names+tuple("map_"+u for u in names))[k],
                     inner=a[m], outer=b[m], dex=base[i,j,k,m]) for i,j,k,m in np.ndindex(base.shape)])
print("FIRE_LOCAL_VERIFIED")
