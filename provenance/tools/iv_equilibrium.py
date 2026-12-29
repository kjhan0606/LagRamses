"""Prepare DDO 154 gas columns in each uniform external field on the live mesh."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.io import FortranFile

from iv_live import (A0, N, DX, X, S, R, RING_WIDTH, BOX_KPC, UNIT_V, FIELDS,
                     fast_poisson, fourth_order_force, discrete_phantom_density,
                     stellar_density, read_grafic)


def potential(density, z):
    newton = fourth_order_force(fast_poisson(density, DX, 2), DX)
    ph = discrete_phantom_density(newton, DX, A0, [0., 0., z*A0])
    return fast_poisson(density+ph, DX, 2)


def write_field(key, array):
    # The field breaks z reflection symmetry. Write all planes in native order.
    path = Path("ic", "ic_"+key)
    with FortranFile(Path("../original", "ic_"+key), "r") as f:
        header = f.read_record(np.uint8)
    with FortranFile(path, "w") as f:
        f.write_record(header)
        for z in range(N):
            f.write_record(array[:, :, z].T.astype("<f4"))
    saved = read_grafic(path, N)
    np.testing.assert_array_equal(saved, array.astype("<f4"))
    return saved


def prepare(tag):
    assert N == 128 and tag in ("weak", "strong")
    seed = json.loads(Path("../seed.json").read_text())
    stars = stellar_density(N, seed)
    rho, p = [read_grafic(Path("../original", "ic_"+k), N) for k in "dp"]
    column = rho.sum(2, keepdims=True)
    cs2 = p.sum(2, keepdims=True)/column
    floor = float(np.float32(1.e-9))
    movable = column-N*floor
    assert movable.min() >= 0 and cs2.min() > 0.
    history = []
    for sweep in range(241):
        phi = potential(rho+stars, FIELDS[tag])
        w = np.exp(-(phi-phi.min(2, keepdims=True))/cs2)
        target = floor+movable*w/w.sum(2, keepdims=True)
        np.testing.assert_allclose(target.sum(2, keepdims=True), column, rtol=2.e-13, atol=0.)
        diff = np.abs(target-rho)
        error = diff.sum()/rho.sum()
        # A small global mass residual alone can hide errors in the outskirts.
        annulus = (S*BOX_KPC >= R[0]-RING_WIDTH/2) & (S*BOX_KPC <= R[-1]+RING_WIDTH/2)
        local = (diff.sum(2, keepdims=True)/column)[annulus].max()
        history.append([sweep, error, local])
        if sweep % 10 == 0:
            print(tag, sweep, error, local, flush=True)
        if error < 2.e-5 and local < 1.e-4:
            break
        rho = .25*rho + .75*target
    else:
        raise RuntimeError(f"{tag} column iteration failed: {history[-1]}")

    # Use the same pressure law throughout each column. Work in log pressure
    # in the active gas to avoid dividing differences across the taper by rho.
    p = rho*cs2
    f = fourth_order_force(phi, DX)
    pressure = fourth_order_force(np.log(p), DX)*cs2
    x, y = X[:, None, None], X[None, :, None]
    radius = S[:, :, None]
    net = f+pressure
    v2 = -(x*net[0]+y*net[1])
    active = rho > 10.*floor
    invalid = active & (v2 < 0)
    v = np.where(active, np.sqrt(np.maximum(v2, 0.)), 0.)
    fields = [rho, -v*y/radius, v*x/radius, np.zeros_like(v), p]
    assert np.isfinite(fields).all()
    Path("ic").mkdir()
    saved = [write_field(k, a) for k, a in zip("duvwp", fields, strict=True)]
    np.testing.assert_allclose(saved[0].sum(2, keepdims=True), column, rtol=1.e-7, atol=0.)
    np.testing.assert_allclose(saved[4].sum(2, keepdims=True), column*cs2, rtol=1.e-7, atol=0.)
    np.testing.assert_allclose(saved[0].mean(), seed["input_mass_code"], rtol=1.e-7, atol=0.)
    seed["input_mass_code"] = float(saved[0].mean())
    seed["external_a0"] = FIELDS[tag]
    seed["negative_rotation_candidate_mass_msun"] = float(
        (seed["gas_mass_msun"]+seed["floor_mass_msun"])*rho[invalid].sum()/rho.sum())
    # The floor is a uniform component. Keep the parent's mass correction
    # separate from its new allocation among all cells.
    seed["uniform_component_fraction"] = floor/rho.mean()
    Path("seed.json").write_text(json.dumps(seed, indent=2, allow_nan=False)+"\n")
    np.savetxt("iteration.csv", history, delimiter=",", header="sweep,mass_l1,max_column_l1",
               fmt=["%d", "%.13e", "%.13e"], comments="")
    z = X[None, None, :]*BOX_KPC
    # Check reflection of the entire source and of the imposed acceleration.
    flipped = potential((rho+stars)[:, :, ::-1], -FIELDS[tag])
    mirror = np.linalg.norm(flipped[:, :, ::-1]-phi)/np.linalg.norm(phi)
    assert mirror < 1.e-11
    print(tag, "reflection", mirror, "invalid", rho[invalid].sum()/rho.sum(), flush=True)
    rows = []
    for r in R:
        m = abs(S*BOX_KPC-r) < RING_WIDTH/2
        def avg(a):
            return np.sum((rho*a)[m])/rho[m].sum()
        zbar = avg(z)
        rows.append(dict(radius_kpc=r, z_kpc=zbar, height_kpc=np.sqrt(avg((z-zbar)**2)),
                         rotation_kms=UNIT_V*avg(v), invalid_fraction=avg(invalid),
                         floor_region_fraction=avg(~active), reflection_l2=mirror))
    with open("columns.csv", "x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    prepare(sys.argv[1])
