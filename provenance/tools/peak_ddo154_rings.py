"""Ring means and quadrupoles of the static force, in the disc plane."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

KPC = 3.0856775814913673e21
ref = json.loads(Path("rings.json").read_text())
r = np.asarray(ref[0]["radii_kpc"])
assert len(r) == 12 and np.all(np.diff(r) > 0)
names = ("disc", "one", "pair", "uniform", "disc_one", "disc_pair")


def sample_planes(path, angles=512):
    options = Path(path, "policy.txt").read_text().split()
    level, box, edge = [float(v.split("=")[1]) for v in options[:3]]
    dx = 2.**-level
    length, time, density, _, _, ms, mg = np.loadtxt(path/"source.txt")
    np.testing.assert_allclose(length/KPC, box)
    rows = (path/"checks.txt").read_text().splitlines()
    assert tuple(line.split()[0] for line in rows) == names
    tests = np.array([line.split()[1:] for line in rows], float)
    assert tests.shape == (6, 10) and np.all(np.isfinite(tests))
    np.testing.assert_allclose(tests[[0, 2, 3, 5], 3:6], 0, atol=1.e-8)
    np.testing.assert_allclose(tests[3, 6:9], tests[1, 3:6], atol=1.e-8)
    np.testing.assert_allclose(tests[4, 3:6], tests[1, 3:6], atol=1.e-8)
    np.testing.assert_allclose(tests[[0, 3], -1], ms+mg, rtol=1.e-9)
    np.testing.assert_allclose(tests[[4, 5], -1], ms+mg+tests[1, -1], rtol=1.e-9)
    theta = np.arange(angles)*2*np.pi/angles
    direction = np.column_stack([np.cos(theta), np.sin(theta)])
    vectors = {}
    for name in names:
        a = np.fromfile(path/(name+".bin"), dtype="<f8").reshape(-1, 9)
        x, y, z = [np.unique(a[:, j]) for j in range(3)]
        assert np.all(np.isfinite(a))
        assert len(x)*len(y)*2 == len(a) == len(np.unique(a[:, :3], axis=0))
        np.testing.assert_array_equal(z, [-dx/2, dx/2])
        for axis in (x, y):
            np.testing.assert_array_equal(np.diff(axis), dx)
            assert axis[2]*box < -r[-1] and axis[-3]*box > r[-1]
        data = a[np.lexsort((a[:, 2], a[:, 1], a[:, 0])), 3:7]
        grid = data.reshape(len(x), len(y), 2, 2, 2).mean(axis=2)
        sample = RegularGridInterpolator((x*box, y*box), grid)
        g = sample(r[:, None, None]*direction)
        vectors[name] = g
    return vectors, theta, direction, length, time, density, tests, dx, box, edge, (x[-1]+dx/2)*box


def measure(path):
    vectors, theta, direction, length, time, density, tests, dx, box, edge, fine_edge = sample_planes(path)
    radial = {name: np.einsum("raij,aj->rai", g, direction)*length/time**2/100
              for name, g in vectors.items()}
    # Inward acceleration in m/s^2. A spatially constant acceleration
    # has zero azimuthal mean and zero m=2 coefficient on each ring.
    mean = {k: v.mean(axis=1).T for k, v in radial.items()}
    n = mean["disc"][0]
    errors = [(mean["uniform"][0]-n)/n]
    for k in ("one", "pair"):
        errors.append((mean["disc_"+k][0]-mean[k][0]-n)/n)
    maxerr = np.max(np.abs(errors))
    assert maxerr < 1.e-4, maxerr
    q = {k: v[1] for k, v in mean.items()}
    for k in ("one", "pair"):
        q["sub_"+k] = q["disc_"+k]-q[k]
    speed = {k: np.sqrt(g*r*KPC/1.e8) for k, g in dict(q, baryon=n).items()
             if k not in ("one", "pair") and np.all(g > 0)}
    assert all(k in speed for k in ["disc", "uniform", "disc_one", "disc_pair", "baryon"])
    diff = {"uniform_disc": speed["uniform"]-speed["disc"],
            "one_uniform": speed["disc_one"]-speed["uniform"],
            "pair_disc": speed["disc_pair"]-speed["disc"]}
    for k, base in (("one", "uniform"), ("pair", "disc")):
        if "sub_"+k in speed:
            diff["sub_"+k+"_"+base] = speed["sub_"+k]-speed[base]
    quad = {k: 2*(v[:, :, 1]*np.cos(2*theta)).mean(axis=1)/q["disc"] for k, v in radial.items()}
    half = max(abs((v[:, ::2, 1].mean(axis=1)-q[k])/q["disc"]).max() for k, v in radial.items())
    print(path.name, "dx_pc", dx*box*1000, "N_error", maxerr, "angular_error", half)
    for k, v in diff.items():
        print(k, "km/s min max last", v.min(), v.max(), v[-1])
    return dict(id=path.name, dx_pc=dx*box*1000, box_kpc=box, edge_parameter_kpc=edge,
                fine_edge_kpc=fine_edge, center_external_a0=tests[1, 3],
                companion_msun=tests[1, -1]*density*length**3/1.98847e33,
                max_newtonian_relative_error=maxerr, max_angular_relative_error=half,
                q_m_s2=q, speed_kms=speed, delta_kms=diff, cos2_relative_to_disc=quad)


if __name__ == "__main__":
    runs = [measure(Path(arg)) for arg in sys.argv[1:]]
    comparisons = []
    for i, a in enumerate(runs):
        for b in runs[i+1:]:
            d = {key: np.max(abs(a["delta_kms"][key]-b["delta_kms"][key]))
                 for key in a["delta_kms"].keys() & b["delta_kms"].keys()}
            base = np.max(abs(a["speed_kms"]["disc"]-b["speed_kms"]["disc"]))
            comparisons.append(dict(ids=[a["id"], b["id"]], max_change_kms=d, max_disc_kms=base))
            print("change", comparisons[-1])
    result = dict(radii_kpc=r, cases=runs, comparisons=comparisons)
    Path("measurement.json").write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False,
                                                   default=lambda v: v.tolist()) + "\n")
