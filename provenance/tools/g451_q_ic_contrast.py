"""Predict the G451 QUMOND long waves from the phases and signed CAMB table.

Compare the prediction at the same gas cells in each nested realization.
The reference never uses coefficients estimated from a zoom field.
"""
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.fft import fftn
from scipy.interpolate import CubicSpline

from lcdm_g434_trace_density import grid, traced


B = 256
RADIUS = 8
J = np.arange(-RADIUS, RADIUS + 1)
DK = 2 * np.pi / 25.
FIELDS = ("ic_deltab", "ic_velbx", "ic_velby", "ic_velbz")
OMEGA = .0493017


def coefficients(seed, transfer, vfact):
    """Positive Fourier gradient of the inverse negative Laplacian in 1LPT."""
    raw = np.loadtxt(transfer)
    np.testing.assert_array_equal(raw[:, 2], raw[:, 6])
    if (raw.shape[1] != 13 or not np.isfinite(raw).all() or not np.all(np.diff(raw[:, 0]) > 0)
            or not np.all(np.min(raw[:, [2, 11]], axis=0) < 0)):
        raise ValueError("Expected signed density and velocity columns for baryons alone")
    spline = CubicSpline(np.log(raw[:, 0]), raw[:, [2, 11]], bc_type="natural", extrapolate=False)
    path = seed / "l/wnoise_0008.bin"
    np.testing.assert_array_equal(np.fromfile(path, dtype="<u4", count=3), [B] * 3)
    noise = np.memmap(path, mode="r", dtype="<f8", offset=12, shape=(B,)*3)
    phase = fftn(noise, norm="ortho")[np.ix_(J, J, J)]
    return predict_modes(phase, spline, vfact)


def predict_modes(phase, spline, vfact):
    modes = np.stack(np.meshgrid(J, J, J, indexing="ij"), axis=-1)
    j2 = np.sum(modes**2, axis=-1)
    mask = (j2 > 0) & (j2 <= RADIUS**2)
    k = DK * np.sqrt(j2[mask])
    density, velocity = spline(np.log(k)).T
    common = phase[mask] * np.sqrt(3.02318319258e-11 * DK**3 * k**.965)
    result = np.zeros((4,) + j2.shape, dtype=complex)
    result[0][mask] = common * density
    # MUSIC differentiates in unit-box coordinates. The GRAFIC velocity
    # writer multiplies by the box length, giving i*k_i/k^2 in h/Mpc units.
    for i in range(3):
        result[i + 1][mask] = 1j * common * velocity * vfact * modes[..., i][mask] * DK / k**2
    if not np.isfinite(result).all() or not np.isfinite(vfact) or vfact <= 0:
        raise ValueError("Nonfinite amplitudes or invalid velocity conversion")
    return result


def model_cells(cube, xyz, width):
    """Evaluate the analytical modes in storage order parent,z,y,x."""
    x = (np.arange(width) + .5) / width - .5
    basis = np.exp(2j * np.pi / B * x[:, None] * J)
    phase = np.exp(2j * np.pi / B * xyz[:, :, None] * J)
    bx, by, bz = (phase[:, i, None, :] * basis for i in range(3))
    v = np.einsum("ijk,nxi->nxjk", cube, bx, optimize=True)
    v = np.einsum("nxjk,nyj->nxyk", v, by, optimize=True)
    v = np.einsum("nxyk,nzk->nzyx", v, bz, optimize=True)
    if np.max(np.abs(v.imag)) > 1.e-12 * np.max(np.abs(v.real)):
        raise ValueError("Predicted long-wave field is not real")
    return v.real.copy()


def detrend(values):
    """Subtract a separate least-squares plane in every level-eight parent."""
    x = np.arange(values.shape[-1], dtype=float)
    x -= x.mean()
    residual = values - values.mean(axis=(1, 2, 3), keepdims=True)
    for axis in (1, 2, 3):
        shape = [1] * 4
        shape[axis] = len(x)
        coord = x.reshape(shape)
        slope = np.mean(residual * coord, axis=(1, 2, 3), keepdims=True) / np.mean(x*x)
        residual -= slope * coord
    return residual


def relative_error(delta, ref):
    return None if ref == 0 else float(delta / ref)


def compare_cells(cube, xyz, width, measured):
    """Accumulate residuals directly to avoid cancellation for weak contrasts."""
    keys = ["ideal", "full", "full_minus_ideal"]
    if "cut" in measured:
        keys += ["cut", "cut_minus_ideal", "full_minus_cut"]
    total = len(xyz) * width**3
    sums = np.zeros((3, len(keys)))
    for start in range(0, len(xyz), 32):
        sl = slice(start, start+32)
        ideal = model_cells(cube, xyz[sl], width)
        full = measured["full"][sl].reshape(ideal.shape)
        values = [ideal, full, full - ideal]
        if "cut" in measured:
            cut = measured["cut"][sl].reshape(ideal.shape)
            values.extend([cut, cut - ideal, full - cut])
        for i, v in enumerate(values):
            sums[0, i] += np.vdot(v, v)
            local = v - v.mean(axis=(1, 2, 3), keepdims=True)
            sums[1, i] += np.vdot(local, local)
            flat = detrend(v)
            sums[2, i] += np.vdot(flat, flat)
    report = {}
    for name, row in zip(("raw", "parent_mean_removed", "parent_plane_removed"), np.sqrt(sums/total)):
        rms = dict(zip(keys, row.tolist()))
        stats = dict(rms=rms, full_residual_over_full=relative_error(rms["full_minus_ideal"], rms["full"]))
        if "cut" in measured:
            stats["cut_residual_over_change"] = relative_error(rms["cut_minus_ideal"], rms["full_minus_cut"])
            stats["change_over_full"] = relative_error(rms["full_minus_cut"], rms["full"])
        report[name] = stats
    return report


def read(folder, name, level):
    return grid(folder / f"level_{level:03}" / name, 99, level, omega_m=OMEGA)


def mode_comparison(folder, prediction):
    output = {}
    for name, ref in zip(FIELDS, prediction):
        field, offset = read(folder, name, 8)
        np.testing.assert_array_equal(offset, 0)
        if field.shape != (B,)*3:
            raise ValueError("Expected a 256-cubed root mesh")
        actual = fftn(field.T.astype(float), norm="forward")[np.ix_(J, J, J)]
        j2 = sum(i*i for i in np.ix_(J, J, J))
        inside = (j2 > 0) & (j2 <= RADIUS**2)
        output[name] = float(np.linalg.norm((actual-ref)[inside]) / np.linalg.norm(ref[inside]))
    return output


def run(seed, table, mode, other):
    log = (seed / "q/music.conf_log.txt").read_text()
    vfact, = re.findall(r"cosmology/vfact\s*=\s*(\S+)", log)
    np.testing.assert_allclose(float(vfact), 241.915681768, rtol=1.e-9, atol=0)
    prediction = coefficients(seed, table, float(vfact))
    shift = json.loads((seed / "regions.json").read_text())["g451"]["shift"]
    xyz = (np.floor(np.loadtxt(seed / "points.txt") * B).astype(int) + shift) % B
    if xyz.shape != (2015, 3) or len(np.unique(xyz, axis=0)) != 2015:
        raise ValueError("Expected all 2015 distinct G451 parents")
    zooms = {"full": seed / "q/ics"}
    out = dict(redshift=99, parents=len(xyz), cutoff_h_per_mpc=RADIUS*DK, vfact=float(vfact),
               reference="Signed CAMB columns 3 and 12 and original L8 phase array, without fitted amplitudes.",
               scope="A residual includes numerical effects from the field solver and sampling as well as mode coupling.",
               levels={})
    if mode == "baseline":
        out["uniform_relative_errors"] = {arm: mode_comparison(other / arm / "ics", prediction)
                                          for arm in ("full", "long")}
        errors = [v for arm in out["uniform_relative_errors"].values() for v in arm.values()]
        if not all(0 <= value <= 2.e-6 for value in errors):
            raise ValueError(f"Check phase, velocity and normalization on the independent periodic grid: {errors}")
    elif mode == "pair":
        zooms["cut"] = other / "q/ics"
    else:
        raise ValueError(mode)
    out["zoom_root_relative_errors"] = {arm: mode_comparison(folder, prediction) for arm, folder in zooms.items()}
    for level in range(9, 14):
        width = 2**(level-8)
        masks = {arm: read(folder, "ic_refmap", level) for arm, folder in zooms.items()}
        reports = {}
        for name, cube in zip(FIELDS, prediction):
            measured = {}
            for arm, folder in zooms.items():
                mask, offset = masks[arm]
                data, start = read(folder, name, level)
                np.testing.assert_array_equal(offset, start)
                measured[arm] = traced(mask, data, offset, xyz, width=width)
                del data
            reports[name] = compare_cells(cube, xyz, width, measured)
            del measured
        out["levels"][level] = dict(cells=len(xyz)*width**3, fields=reports)
        print("Measured", level, out["levels"][level]["cells"], flush=True)
    return out


if __name__ == "__main__":
    result = run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4]))
    Path("contrast.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
