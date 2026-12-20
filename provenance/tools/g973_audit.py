"""Check common G973 coordinates and reconstruct signed low-frequency modes."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn

sys.path.insert(0, str(Path.cwd()))
from lcdm_g434_trace_density import grid, traced
from lcdm_g434_mode_pairs import EDGES, gas_zero_mode, metrics, parent_modes
from qumond_parent_spectra import spline

OMEGA = {"q": .0493017, "l": .315, "old": .315}
GAS = ["deltab", "velbx", "velby", "velbz"]
CDM = [p+a for p in ("velc", "posc") for a in "xyz"]


def read(key, level, field):
    path = Path(key)/f"ics/level_{level:03d}"/("ic_"+field)
    return grid(path, 99, level, omega_m=OMEGA[key])


def write(name, data):
    Path(name+".json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


def check_grids():
    levels = []
    for level in range(8, 13):
        mask, offset = read("old", level, "refmap")
        assert np.all((mask == 0) | (mask == 1))
        row = dict(level=level, offset=offset.tolist(), size_xyz=list(mask.shape[::-1]),
                   marked=int(mask.sum(dtype=float)))
        for key in ("q", "l"):
            for field in ["refmap", "pvar_00001"] + GAS + (CDM if key == "l" else []):
                arr, pos = read(key, level, field)
                assert arr.shape == mask.shape and np.array_equal(pos, offset)
                assert np.isfinite(arr).all()
                if field in ("refmap", "pvar_00001"):
                    assert np.array_equal(arr, mask)
                if field == "deltab":
                    row[key] = {"min_density_ratio": 1+float(arr.min()),
                                "max_density_ratio": 1+float(arr.max())}
                    if level == 8:
                        row[key]["zero_mode"] = gas_zero_mode(arr)
        levels.append(row)
    write("grids", levels)
    assert levels[-1]["marked"] == 14863032
    assert min(r[key]["min_density_ratio"] for r in levels for key in ("q", "l")) > .1
    return mask, offset


def real_space(mask, offset):
    cells = (np.floor(np.loadtxt("points.txt")*256).astype(int)+[-56, 91, 34]) % 256
    assert cells.shape == (989, 3)
    use = mask == 1
    output = {}
    for region in ("trace", "mask"):
        def take(key, field):
            data, origin = read(key, 12, field)
            assert np.array_equal(origin, offset) and data.shape == mask.shape
            if region == "trace":
                return traced(mask, data, offset, cells).ravel()
            return data[use].astype(float)

        def summary(first, second, names):
            # Centred vector correlation removes a separate bulk flow in each volume.
            s11 = s22 = s12 = d2 = 0.
            means = []
            for field in names:
                x, y = take(first, field), take(second, field)
                assert np.isfinite(x).all() and np.isfinite(y).all()
                means.append([x.mean(), y.mean()])
                d2 += np.mean((x-y)**2)
                x -= means[-1][0]
                y -= means[-1][1]
                s11 += x.dot(x)/len(x)
                s22 += y.dot(y)/len(y)
                s12 += x.dot(y)/len(y)
            return dict(n=len(x), means=np.array(means).T.tolist(),
                        centred_rms=[np.sqrt(s11), np.sqrt(s22)],
                        centred_ratio=np.sqrt(s11/s22), correlation=s12/np.sqrt(s11*s22),
                        raw_difference_rms=np.sqrt(d2))
        for left, right in (("q", "l"), ("l", "old")):
            output[f"{region}_{left}_{right}"] = {
                "delta": summary(left, right, GAS[:1]),
                "velocity_km_s": summary(left, right, GAS[1:])}
    write("locations", output)


def large_scales(keys):
    select, weight, radius, k, wave = parent_modes()
    f = Path("old/g973/wnoise_0009.bin")
    np.testing.assert_array_equal(np.fromfile(f, "<u4", 3), [512]*3)
    cache = np.memmap(f, mode="r", dtype="<f8", offset=12, shape=(512,)*3)
    x, y, z = [np.rint(w*25/(2*np.pi)).astype(int) for w in wave]
    # Noise is in the translated zoom frame already. Only move the cell centres.
    w = rfftn(cache.T, norm="ortho", workers=1)[z % 512, y % 512, x]
    w *= np.exp(.5j*np.pi*(x+y+z)/256)
    bands = {}
    for key in keys:
        if key == "old":
            power, vfact = 3.02318319258e-11, 561.248552588
            table = np.loadtxt("old/200/transfer_z99.dat")
        else:
            norm = json.loads(Path(key, "normalization.json").read_text())
            power = norm["force_pnorm"]
            vfact = norm["lcdm_velocity_factor" if key == "l" else "velocity_factor_km_s_per_Mpc_h"]
            table = np.loadtxt(Path(key, "transfer_z99.dat"))
        amp = w*np.sqrt(power*(2*np.pi/25)**3*k**.965)

        def modes(field):
            data, origin = read(key, 8, field)
            assert data.shape == (256,)*3 and not origin.any()
            return rfftn(data.astype(float), workers=1)[select]/256**3

        for field, col, scale in [("deltab", 2, 1.), ("velb", 11, vfact)] + (
                [] if key == "q" else [("posc", 1, 1.), ("velc", 10, vfact)]):
            theory = amp*spline(table, col, k)*scale
            actual = modes(field) if col == 2 else sum(
                -1j*ki*modes(field+a) for ki, a in zip(wave, "xyz", strict=True))
            rows = []
            for lo, hi in zip(EDGES[:-1], EDGES[1:], strict=True):
                use = (radius >= lo) & (radius < hi)
                measured, predicted, wt = actual[use], theory[use], weight[use]
                result = metrics(measured, predicted, wt)
                shifted = predicted*np.exp(-1j*wave[0][use]*25/256)
                result.update(bounds=[int(lo), int(hi)], modes=int(wt.sum()),
                              shifted_x=metrics(measured, shifted, wt)["correlation"])
                rows.append(result)
            bands[key+"_"+field] = rows
    write("bands", bands)


if __name__ == "__main__":
    if sys.argv[1:] == ["control"]:
        large_scales(["old"])
    else:
        real_space(*check_grids())
        large_scales(["q", "l"])
