"""Predict the short gas response using the initial comoving mass flux."""
from pathlib import Path
import re

import numpy as np
from qumond_peak_zoom_registration import cube


def interval(key):
    root = Path(key)
    text = (root / "rank_0.log").read_text()
    if key == "l":
        rows = re.findall(r"\[RAR_FRW_CLOCK\] level=\s*14 end=\s*(\S+) dt=\s*(\S+)", text)
        end, dt = np.array(rows, dtype=float).T
        assert len(end) == 9
        start = end - dt
    else:
        rows = [line.split()[:4] for line in text.split("RAR_QUMOND_EVOLVE_END_V1")[1:]]
        index, start, end, dt = np.array(rows[:8], dtype=float).T
        np.testing.assert_array_equal(index, np.arange(8))
    assert np.all(dt > 0)
    np.testing.assert_allclose(end - start, dt, atol=2e-12, rtol=0)
    np.testing.assert_allclose(end[:-1], start[1:], atol=2e-12, rtol=0)
    info = (root / "output_00001/info_00001.txt").read_text()
    checkpoint = float(re.search(r"(?m)^time\s*=\s*(\S+)", info)[1])
    np.testing.assert_allclose(end[-1], checkpoint, atol=2e-12, rtol=0)
    return dt.sum()


def derivative(flux, axis, order):
    def offset(n):
        window = [slice(2, -2)] * 3
        window[axis] = slice(2 + n, len(flux) - 2 + n)
        return flux[tuple(window)]

    diff = offset(1) - offset(-1)
    if order == 2:
        return diff / 2
    assert order == 4
    return (8 * diff - offset(2) + offset(-2)) / 12


def predict(key, seed, elapsed):
    root = Path(key, "ic14")
    raw, header = cube(root / "ic_deltab")
    dx, a0, h0 = header[3], header[7], header[10]
    origin = np.array(header[4:7]) / dx
    np.testing.assert_allclose(origin, origin.round(), atol=.002, rtol=0)
    start = 8160 - origin.round().astype(int)
    window = tuple(slice(i-2, i+130) for i in start)
    assert min(start) >= 2
    density = raw.T[window].astype(float)
    assert density.shape == (132,)*3 and np.min(density) > -1
    np.testing.assert_array_equal(density[2:-2, 2:-2, 2:-2], seed)
    del raw
    mask, shape = cube(root / "ic_refmap")
    assert shape == header and np.all(mask.T[window] == 1)
    del mask
    # dtau = H0 dt/a^2. GRAFIC v is in peculiar km/s and dx in comoving Mpc.
    step = -elapsed * a0 / (h0 * dx)
    result = {order: np.zeros_like(seed) for order in (2, 4)}
    for i, axis in enumerate("xyz"):
        v, shape = cube(root / ("ic_velb" + axis))
        assert shape == header
        flux = (1 + density) * v.T[window]
        for order in result:
            result[order] += step * derivative(flux, i, order)
        del v
    return result


def predictions(data):
    x = np.indices((10,)*3, dtype=float)
    for axis in range(3):
        for order in (2, 4):
            np.testing.assert_allclose(derivative(3*x[axis] + x[(axis+1)%3]**2, axis, order), 3)
    times = {k: interval(k) for k in ("q", "n", "qs", "ns", "l")}
    for k in ("n", "qs", "ns"):
        np.testing.assert_allclose(times[k], times["q"], atol=1e-12, rtol=0)
    for key in ("q", "qs", "l"):
        for order, predicted in predict(key, data["l0" if key == "l" else "b0"], times[key]).items():
            data[f"{key}_pred{order}"] = predicted
    return times


def compare(f, describe):
    result = {}
    for order in (2, 4):
        def p(key):
            return f[f"{key}_pred{order}"]
        exchange = p("qs") - p("q")
        result[order] = {
            "q_exchange": describe(exchange, f["qs"] - f["q"]),
            "n_exchange": describe(exchange, f["ns"] - f["n"]),
            "q_change": describe(p("q"), f["q"] - f["b0"]),
            "qs_change": describe(p("qs"), f["qs"] - f["b0"]),
            "l_change": describe(p("l"), f["l"] - f["l0"]),
            "qs_vs_l_final": describe(f["b0"] + p("qs"), f["l"]),
        }
    return result
