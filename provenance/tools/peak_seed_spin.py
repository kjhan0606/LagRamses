"""Eulerian gas specific angular momentum at the same comoving peak."""
import json
from pathlib import Path
import struct

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC

# The cuRamses patch uses the same rounded Mpc for length and time.
# Initial GRAFIC lengths are in comoving Mpc. Velocities are already km/s.
RUN_MPC_CM = 3.08e24
CASES = ("q", "n", "qs", "ns", "l")


def initial(case, centre):
    header = None
    data = []
    for name in ("refmap", "deltab", "velbx", "velby", "velbz"):
        path = Path(case, "ic14", "ic_" + name)
        with path.open("rb") as f:
            a, *h, b = struct.unpack("<i3i9fi", f.read(56))
        assert a == b == 48 and (header is None or h == header)
        header = h
        nx, ny, nz = h[:3]
        records = np.memmap(path, mode="r", offset=56, dtype="<f4", shape=(nz, nx * ny + 2))
        assert (records[:, [0, -1]].view("<i4") == 4 * nx * ny).all()
        offset = np.array(h[4:7]) / h[3]
        np.testing.assert_allclose(offset, np.rint(offset), atol=.002, rtol=0)
        start = centre - np.rint(offset).astype(int) - 64
        assert (start >= 0).all() and (start + 128 <= h[:3]).all()
        region = tuple(slice(i, i + 128) for i in start)
        x = records[:, 1:-1].reshape(nz, ny, nx).T[region].astype(float)
        assert np.isfinite(x).all()
        if name == "refmap":
            assert (x == 1).all()
        else:
            data.append(x)
    assert data[0].min() > -1
    np.testing.assert_allclose([h[7], h[8], h[10]], [.01, .315 if case == "l" else .0493017, 67.36],
                               rtol=1e-6)
    return (1 + data[0], np.stack(data[1:], axis=-1)), (h[7], h[3] * h[7] * RUN_MPC_CM / (100 * M_PER_KPC))


def endpoint(case, centre):
    path = Path(case, "output_00001/data_00001.h5")
    rho = np.full((128,) * 3, np.nan)
    v = np.empty(rho.shape + (3,))
    with h5py.File(path) as h:
        attrs = h["header"].attrs
        assert attrs["nstep_coarse"].item() == (9 if case == "l" else 8)
        if case != "l":
            assert attrs["qumond_source_generation"].item() == 8
        epoch, box, h0, om = [attrs[k].item() for k in ("aexp", "boxlen_ini", "h0", "omega_m")]
        units = physical_units(path, epoch, box, h0, om)
        np.testing.assert_allclose(units.box_kpc * 100 * M_PER_KPC,
                                   epoch * box * RUN_MPC_CM / (h0 / 100), rtol=1e-12, atol=0)
        np.testing.assert_allclose(units.time_seconds, epoch**2 * RUN_MPC_CM / (h0 * 1e5),
                                   rtol=1e-12, atol=0)
        g, u = h["amr/level_14"], h["hydro/level_14"]
        parents = grid_parent_coordinates(np.column_stack([g[f"xg_{j}"][:] for j in (1, 2, 3)]), 14)
        for start in range(0, len(parents), 65536):
            sl = slice(start * 8, (start + 65536) * 8)
            i = np.flatnonzero(g["son_flag"][sl] == 0)
            xyz = 2 * parents[start + i // 8] + CHILD_BITS[i % 8] - (centre - 64)
            keep = np.all((xyz >= 0) & (xyz < 128), axis=1)
            if not keep.any():
                continue
            i, pos = i[keep], tuple(xyz[keep].T)
            assert np.unique(np.ravel_multi_index(pos, rho.shape)).size == len(i)
            assert np.isnan(rho[pos]).all()
            mass = u["uold_1"][sl][i]
            tag = u["uold_18" if case == "l" else "uold_19"][sl][i]
            assert (mass > 0).all() and (tag > .5 * mass).all() and np.isfinite(tag).all()
            rho[pos] = mass
            for j in range(3):
                v[pos + (j,)] = u[f"uold_{j+2}"][sl][i] / mass
    assert np.isfinite(rho).all() and np.isfinite(v).all()
    lines = path.with_name("info_00001.txt").read_text().splitlines()
    ob, = [float(val.replace("D", "E")) for line in lines
           for k, sep, val in [line.partition("=")] if sep and k.strip() == "omega_b"]
    assert ob > 0
    rho *= om / ob
    v *= units.box_kpc * M_PER_KPC / units.time_seconds / 1000
    return (rho, v), (epoch, units.box_kpc / 16384)


def check_endpoint(states, geometry):
    prior = json.loads(Path("prior.json").read_text())
    np.testing.assert_allclose(geometry, [prior["epoch"], prior["dx_m"] / M_PER_KPC], rtol=1e-10)
    for j, key in enumerate(("delta", "v")):
        q, n, qs, ns = (states[k][j][16:-16, 16:-16, 16:-16] for k in CASES[:4])
        for name, field in zip(("original", "swapped", "interaction"),
                               (q-n, qs-ns, (qs-ns)-(q-n))):
            square = field**2 if j == 0 else (field**2).sum(axis=-1) * 1e6
            np.testing.assert_allclose(np.sqrt(square.mean()), prior["summary"][key][name+"_rms"],
                                       rtol=1e-9, atol=1e-14)


def derivative(x, axis, order):
    d = (np.roll(x, -1, axis) - np.roll(x, 1, axis)) / 2
    if order == 2:
        return d
    return (4*d - (np.roll(x, -2, axis) - np.roll(x, 2, axis))/4) / 3


def spin(x, v, mass):
    # Subtract both means even though either centring would suffice analytically.
    p = mass / mass.sum()
    return p @ np.cross(x - p @ x, v - p @ v)


def aperture(radius, smooth):
    half = radius + 3
    line = np.arange(2 * half) + .5 - half
    grid = np.stack(np.meshgrid(line, line, line, indexing="ij"), axis=-1)
    t = np.maximum(1 - (grid**2).sum(axis=-1)/radius**2, 0)
    w = t**3 if smooth else (t > 0).astype(float)
    gradients = {}
    if smooth:
        # -grad(psi) = x w. Its stencil reaches two cells beyond the window.
        psi = radius**2 / 8 * t**4
        for order in (2, 4):
            gradients[order] = -np.stack([derivative(psi, i, order) for i in range(3)], axis=-1)
    sl = (slice(64-half, 64+half),) * 3
    return sl, grid, w, gradients


def measure(states, radius, smooth, dx):
    sl, grid, w, gradients = aperture(radius, smooth)
    inside = w > 0
    x = grid[inside]
    weights = w[inside]
    rows = {}
    for case, (rho, v) in states.items():
        velocity = v[sl][inside]
        # A common bulk velocity cancels exactly in the continuum.
        bulk = (weights / weights.sum()) @ velocity
        j = spin(x, velocity, weights * rho[sl][inside])
        volume = spin(x, velocity, weights)
        row = dict(mass=j, volume=volume, density_weighting=j-volume)
        for order, grad in gradients.items():
            row[f"curl{order}"] = np.cross(grad, v[sl]-bulk).sum(axis=(0, 1, 2)) / weights.sum()
        rows[case] = {k: dx * value for k, value in row.items()}
    for key, a, b in (("original", "q", "n"), ("swapped", "qs", "ns"),
                      ("interaction", "swapped", "original"), ("full", "q", "l"),
                      ("swap_minus_l", "qs", "l")):
        rows[key] = {k: rows[a][k]-rows[b][k] for k in rows[a]}
    return rows


def controls():
    sl, grid, w, gradients = aperture(8, True)
    x, y, z = np.moveaxis(grid, -1, 0)
    rotation = np.stack((-y, x, 0*z), axis=-1)
    potential = np.stack((2*x+y, x+3*y, z), axis=-1)
    expected = [0, 0, np.sum(w * (x*x+y*y)) / w.sum()]
    def angular(v):
        return spin(grid.reshape(-1, 3)+11, v.reshape(-1, 3)+[17, -2, 3], w.ravel())
    np.testing.assert_allclose(angular(rotation), expected, atol=1e-12)
    np.testing.assert_allclose(angular(potential), 0, atol=1e-12)
    psi = 8 * np.maximum(1 - (x*x+y*y+z*z)/64, 0)**4
    rng = np.random.default_rng(171)
    for order, grad in gradients.items():
        for flow in (rotation, potential, rng.normal(size=grid.shape)):
            curl = sum(np.cross(e, derivative(flow, i, order)) for i, e in enumerate(np.eye(3)))
            direct = np.sum(psi[..., None]*curl, axis=(0, 1, 2))
            adjoint = np.cross(grad, flow).sum(axis=(0, 1, 2))
            np.testing.assert_allclose(adjoint/w.sum(), direct/w.sum(), atol=1e-12)


def main():
    assert __debug__
    controls()
    centre = np.asarray(json.loads(Path("target.json").read_text())["shifted_box"])*16384
    np.testing.assert_array_equal(centre, [8224]*3)
    out = dict(run_mpc_cm=RUN_MPC_CM, centre_edge=centre.tolist(), units="kpc km/s")
    print("epoch window R_cells contrast |mass| |volume| |mass-volume| |curl2| |curl4|")
    for name, reader in (("initial", initial), ("endpoint", endpoint)):
        states, geometry = {}, {}
        for case in CASES:
            states[case], geometry[case] = reader(case, centre.astype(int))
            np.testing.assert_allclose(geometry[case], geometry["q"], rtol=1e-10, atol=0)
        a, dx = geometry["q"]
        if name == "initial":
            for left, right in (("q", "n"), ("qs", "ns")):
                for i in (0, 1):
                    np.testing.assert_array_equal(states[left][i], states[right][i])
            np.testing.assert_array_equal(states["q"][0], states["qs"][0])
            shift = states["qs"][1] - states["l"][1]
            spread = np.ptp(shift, axis=(0, 1, 2))
            out["swap_offset_range_kms"] = spread.tolist()
            assert spread.max() < 1e-4
        else:
            check_endpoint(states, (a, dx))
            np.testing.assert_allclose(dx/a, out["initial"]["dx_kpc"]/out["initial"]["a"], rtol=1e-6)
        out[name] = section = dict(a=a, dx_kpc=dx, apertures={})
        for smooth in (False, True):
            window = "taper" if smooth else "sphere"
            for radius in (16, 32, 48, 60):
                rows = measure(states, radius, smooth, dx)
                section["apertures"][f"{window}_{radius}"] = rows
                for k, row in rows.items():
                    if name == "initial" and k in ("original", "swapped", "interaction"):
                        assert np.array_equal(row["mass"], np.zeros(3))
                    print(name, window, radius, k, *(f"{np.linalg.norm(v):.7g}" for v in row.values()))
    Path("summary.json").write_text(json.dumps(out, default=lambda x: x.tolist(), indent=2,
                                               allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
