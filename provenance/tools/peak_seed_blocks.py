"""Partition the same marked L14 density variance by physical scale at z=99."""
import json
from pathlib import Path

import numpy as np
from scipy.io import FortranFile


def read(name):
    with FortranFile(name) as f:
        h = f.read_record("u1")
        assert len(h) == 48
        nx, ny, nz = h[:12].view("<i4")
        x = np.empty((nz, ny, nx), dtype=np.float32)
        for plane in x:
            plane[:] = f.read_reals("<f4").reshape(ny, nx)
        assert np.isfinite(x).all()
        return h, x


def coarsen(x):
    # Pad the high faces with zero weight. Blocks start at the patch origin.
    z, y, w = x.shape
    if any(n % 2 for n in x.shape):
        x = np.pad(x, [(0, n % 2) for n in x.shape])
    return x.reshape((z+1)//2, 2, (y+1)//2, 2, (w+1)//2, 2).sum(axis=(1, 3, 5))


if __name__ == "__main__":
    hq, q = read("q/ic14/ic_deltab")
    hl, l = read("l/ic14/ic_deltab")
    hm, m = read("q/ic14/ic_pvar_00014")
    hb, b = read("l/ic14/ic_pvar_00013")
    assert np.array_equal(hq, hm) and np.array_equal(hl, hb) and np.array_equal(hq[:32], hl[:32])
    assert np.array_equal(m, b) and np.all((m == 0) | (m == 1))
    del b
    dx, _, _, _, a = hq[12:32].view("<f4")
    assert np.isclose(a, .01)
    count = int(m.sum(dtype=float))
    assert count == json.loads(Path("masks.json").read_text())["14"]["marked"] == 30114000
    weights = m.astype(float)
    del m
    means = [float(np.sum(x * weights) / count) for x in (q, l)]
    fields = [(x.astype(float) - mean) * weights for x, mean in zip((q, l), means)]
    del q, l
    # GRAFIC lengths are comoving Mpc. Check against the 100 Mpc/h parent.
    h = float(hq[40:44].view("<f4")[0]) / 100
    width = float(dx) * float(a) * 1e6
    np.testing.assert_allclose(width, 100 / h / 16384 * .01 * 1e6, rtol=1e-5)
    bands = []
    step = 1
    while True:
        mask = weights > 0
        u, v = [x[mask] / np.sqrt(weights[mask]) for x in fields]
        cov = np.array([u @ u, v @ v, u @ v]) / count
        if step == 1:
            total = cov
        else:
            qq, ll, ql = prev - cov
            assert qq > 0 and ll > 0 and ql**2 <= qq * ll * (1 + 1e-9)
            bands.append(dict(block_cells=step, block_pc=step*width, rms_q=np.sqrt(qq),
                              rms_l=np.sqrt(ll), ratio=np.sqrt(qq/ll), cosine=ql/np.sqrt(qq*ll),
                              fraction_q=qq/total[0], fraction_l=ll/total[1]))
        if len(u) == 1:
            break
        prev = cov
        weights = coarsen(weights)
        fields = [coarsen(x) for x in fields]
        step *= 2

    for key in ("fraction_q", "fraction_l"):
        assert abs(sum(row[key] for row in bands) - 1) < 1e-12
    print(json.dumps(dict(cells=count, cell_pc=width, means_ql=means, rms_ql=np.sqrt(total[:2]).tolist(),
                          cosine=total[2]/np.sqrt(total[0]*total[1]), bands=bands), indent=2, allow_nan=False))
