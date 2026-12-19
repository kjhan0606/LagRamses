"""Compare four early baryonic states on one resolved, tagged L14 region."""

import json
import sys
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from peak_zoom_curl import load_leaves
from ramses_snapshot_units import M_PER_KPC, physical_units


def read_density(path, centre):
    """Read rho on the same physical cells used by the existing vector reader."""
    lo = centre - 64
    rho = np.full((128, 128, 128), np.nan)
    with h5py.File(path) as h:
        g, u = h["amr/level_14"], h["hydro/level_14"]
        parents = grid_parent_coordinates(np.column_stack([g[f"xg_{j}"][:] for j in (1, 2, 3)]), 14)
        for start in range(0, len(parents), 65536):
            sl = slice(start * 8, (start + 65536) * 8)
            indices = np.flatnonzero(g["son_flag"][sl] == 0)
            xyz = 2 * parents[start + indices // 8] + CHILD_BITS[indices % 8] - lo
            selected = np.all((xyz >= 0) & (xyz < 128), axis=1)
            indices, xyz = indices[selected], xyz[selected]
            if not len(indices):
                continue
            pos = tuple(xyz.T)
            assert np.unique(np.ravel_multi_index(pos, rho.shape)).size == len(indices)
            assert np.isnan(rho[pos]).all()
            values = u["uold_1"][sl][indices]
            tag = u["uold_19"][sl][indices]
            assert (values > 0).all() and (tag > 0.5 * values).all()
            rho[pos] = values
    assert np.isfinite(rho).all()
    return rho


def vector_crop(path, centre, field):
    value, mask, origin, _ = load_leaves("q", path, field)
    start = centre - origin - 64
    assert (start >= 0).all() and (start + 128 <= mask.shape).all()
    region = tuple(slice(int(i), int(i + 128)) for i in start)
    assert mask[region].all()
    return value[(slice(None),) + region].copy()


def read(case, centre):
    path = Path(case, "output_00001/data_00001.h5")
    with h5py.File(path) as h:
        a = h["header"].attrs
        assert a["nstep_coarse"].item() == a["qumond_source_generation"].item() == 8
        epoch = a["aexp"].item()
        omega_m = a["omega_m"].item()
        units = physical_units(path, epoch, *(a[k].item() for k in ("boxlen_ini", "h0", "omega_m")))
    info = path.with_name("info_00001.txt")
    baryon_values = [float(v.replace("D", "E")) for line in info.read_text().splitlines()
                     for k, sep, v in [line.partition("=")] if sep and k.strip() == "omega_b"]
    assert len(baryon_values) == 1 and baryon_values[0] > 0
    density_factor = omega_m / baryon_values[0]
    length = units.box_kpc * M_PER_KPC
    delta = read_density(path, centre) * density_factor - 1.0
    velocity = vector_crop(path, centre, "velocity") * (length / units.time_seconds)
    gravity = vector_crop(path, centre, "gravity") * (length / units.time_seconds**2)
    return {"delta": delta, "v": velocity, "g": gravity}, (epoch, length / 16384, units.time_seconds, density_factor)


def divergence(vector, step, dx, margin=16):
    """Central derivative on the same interior; never wrap crop boundaries."""
    assert vector.shape == (3, 128, 128, 128) and 0 < step <= margin
    core = [slice(margin, -margin)] * 3
    answer = np.zeros((128 - 2 * margin,) * 3)
    for axis in range(3):
        plus, minus = core.copy(), core.copy()
        plus[axis] = slice(margin + step, 128 - margin + step)
        minus[axis] = slice(margin - step, 128 - margin - step)
        answer += (vector[(axis,) + tuple(plus)] - vector[(axis,) + tuple(minus)]) / (2 * step * dx)
    return answer


def rms(x):
    return float(np.sqrt(np.mean(np.sum(x * x, axis=0) if x.ndim == 4 else x * x)))


def centre_field(x):
    return x - x.mean(axis=tuple(range(1, x.ndim)), keepdims=True) if x.ndim == 4 else x - x.mean()


def dot(x, y):
    return float(np.mean(np.sum(x * y, axis=0) if x.ndim == 4 else x * y))


def correlation(x, y):
    xraw, yraw = rms(x), rms(y)
    x, y = centre_field(x), centre_field(y)
    denom = rms(x) * rms(y)
    threshold = 64 * np.finfo(float).eps
    if denom == 0 or rms(x) <= threshold * xraw or rms(y) <= threshold * yraw:
        return None
    value = dot(x, y) / denom
    if abs(value) > 1 + 5e-12:
        raise ArithmeticError("Correlation exceeds the roundoff allowance")
    return float(np.clip(value, -1, 1))


def response(fields):
    q, n, qs, ns = fields
    original = q - n
    swapped = qs - ns
    interaction = swapped - original
    scale = max(float(np.max(np.abs(x))) for x in fields)
    floor = 64 * np.finfo(float).eps * max(scale, np.finfo(float).tiny)
    np.testing.assert_allclose(interaction, (qs - q) - (ns - n), rtol=0, atol=floor)
    den = dot(original, original)
    row = {
        "original_rms": rms(original),
        "swapped_rms": rms(swapped),
        "interaction_rms": rms(interaction),
        "interaction_centered_rms": rms(centre_field(interaction)),
        "subtraction_roundoff_bound_per_component": floor,
        "interaction_projection_on_original": dot(interaction, original) / den if den > 0 else None,
        "response_centered_correlation": correlation(original, swapped),
    }
    return interaction, row


def test():
    x, y, z = np.indices((128,) * 3, dtype=float)
    vector = np.array([2 * x, -3 * y, 5 * z])
    for s in (1, 4, 16):
        np.testing.assert_allclose(divergence(vector, s, 2.), 2.)
    original = x[16:-16, 16:-16, 16:-16]
    interaction, result = response((2 * original, original, 5 * original, 2 * original))
    np.testing.assert_allclose(interaction, 2 * original)
    np.testing.assert_allclose(result["interaction_projection_on_original"], 2.)
    translated, _ = response((2 * original, original, 2 * original + 8, original + 8))
    assert not translated.any()
    assert correlation(np.ones(10), np.ones(10)) is None
    assert correlation(np.ones(10), np.ones(10) + 1e-15 * np.arange(10)) is None


test()
mode = sys.argv[1]
assert mode in ("pilot", "calibrated")
centre = np.asarray(json.loads(Path("target.json").read_text())["shifted_box"]) * 16384
np.testing.assert_array_equal(centre, [8224] * 3)
fields, geometry = {}, {}
for name in (("q", "n") if mode == "pilot" else ("q", "n", "qs", "ns")):
    fields[name], geometry[name] = read(name, centre.astype(int))
    np.testing.assert_allclose(geometry[name], geometry["q"], rtol=1e-10, atol=0)
if mode == "pilot":
    # Identical original and exchanged states test the zero interaction path.
    fields["qs"] = {k: v.copy() for k, v in fields["q"].items()}
    fields["ns"] = {k: v.copy() for k, v in fields["n"].items()}

interactions, summary = {}, {}
interior = (slice(16, -16),) * 3
for name in ("delta", "v", "g"):
    arrays = [fields[k][name][(slice(None),) + interior] if name != "delta" else fields[k][name][interior]
              for k in ("q", "n", "qs", "ns")]
    interactions[name], summary[name] = response(arrays)

summary["derivatives"] = {}
for step in (1, 4, 16):
    results = {}
    for name in ("v", "g"):
        arrays = [divergence(fields[k][name], step, geometry["q"][1]) for k in ("q", "n", "qs", "ns")]
        value, row = response(arrays)
        results[name] = value
        summary["derivatives"].setdefault(str(step), {})[name] = row
    summary["derivatives"][str(step)]["corr_delta_minus_div_v"] = correlation(interactions["delta"], -results["v"])
    summary["derivatives"][str(step)]["corr_delta_minus_div_g"] = correlation(interactions["delta"], -results["g"])
summary["corr_v_g"] = correlation(interactions["v"], interactions["g"])
if mode == "pilot":
    assert all(summary[k]["interaction_rms"] == 0 for k in ("delta", "v", "g"))
    assert all(summary["derivatives"][str(s)][k]["interaction_rms"] == 0 for s in (1, 4, 16) for k in ("v", "g"))
print(json.dumps(dict(mode=mode, epoch=geometry["q"][0], dx_m=geometry["q"][1],
                      density_normalization="baryon mean", rho_code_to_baryon_mean=geometry["q"][3],
                      interior_side=96, units=dict(delta="dimensionless", v="m/s", g="m/s^2",
                                                   div_v="1/s", div_g="1/s^2"),
                      summary=summary), indent=2, allow_nan=False))
