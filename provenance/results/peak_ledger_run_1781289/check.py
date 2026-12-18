"""Match independent fine-side exports to post-exchange changes at each coarse leaf."""
import json
from pathlib import Path

import numpy as np

sent = np.dtype([("xyz", "<i4", 3), ("face", "<i4"), ("state", "<f8", 18), ("flux", "<f8", 18)])
owner = np.dtype([("xyz", "<i4", 3), ("count", "<i4"), ("state", "<f8", 18),
                  ("residual", "<f8", 18), ("scale", "<f8", 18)])


def read(prefix, lev, dtype, ranks_total=8):
    rows, ranks = [], []
    for rank in range(1, ranks_total+1):
        path = Path(f"{prefix}.{lev:02}.{rank:02}")
        assert path.stat().st_size % dtype.itemsize == 0
        rows.append(np.fromfile(path, dtype))
        ranks.append(np.full(len(rows[-1]), rank))
    return np.concatenate(rows), np.concatenate(ranks)


def index(rows, level):
    return np.ravel_multi_index(rows["xyz"].T, (2**level,)*3)


def audit(lev, ranks_total=8):
    src, senders = read("sent", lev, sent, ranks_total)
    dst, receivers = read("owner", lev-1, owner, ranks_total)
    x, y = index(src, lev-1), index(dst, lev-1)
    assert len(np.unique(y)) == len(y) > 0
    order = y.argsort()
    loc = order[np.searchsorted(y[order], x)]
    np.testing.assert_array_equal(y[loc], x)
    np.testing.assert_array_equal(dst["count"], np.bincount(loc, minlength=len(dst)))
    h = src["face"]
    assert np.all((1 <= h) & (h <= 6))
    assert np.all(np.unique(6*x+h, return_counts=True)[1] == 4)
    np.testing.assert_allclose(src["state"], dst["state"][loc], rtol=1e-13, atol=0)
    contribution = np.where(h[:, None] % 2, -0.125, 0.125)*src["flux"]
    predicted = np.zeros_like(dst["residual"])
    scale = dst["scale"].copy()
    np.add.at(predicted, loc, contribution)
    np.add.at(scale, loc, abs(contribution))
    error = abs(predicted-dst["residual"])
    assert np.isfinite(scale).all() and np.all(error <= 64*np.finfo(float).eps*scale)
    remote = int(np.count_nonzero(senders != receivers[loc]))
    return dict(subfaces=len(x), remote=remote, owners=len(y),
                max_abs_error=error.max(axis=0).tolist(),
                max_scaled_error=float(np.divide(error, scale, out=np.zeros_like(error), where=scale>0).max()))


if __name__ == "__main__":
    results = {lev: audit(lev) for lev in range(9, 15)}
    assert sum(r["remote"] for r in results.values()) > 0
    baseline = json.loads(Path("baseline.json").read_text())
    grids = json.loads(Path("summary.json").read_text())["initial_grids"]
    seen = set()
    changes = faces = leaves = 0
    for line in Path("run.log").read_text().splitlines():
        if not line.startswith("AMR_LEDGER "):
            continue
        _, rank, lev, n, nf, changed, cfl, rho, eint, passive = line.split()
        assert (rank, lev) not in seen
        seen.add((rank, lev))
        if int(n)==0:
            assert int(nf)==int(changed)==0 and float(cfl)==0
            continue
        assert 0 < float(cfl) < 1 and min(float(rho), float(eint)) > 0 and float(passive) >= 0
        faces += int(nf)
        changes += int(changed)
        leaves += int(n)
    assert seen == {(str(r), str(l)) for r in range(1, 9) for l in range(8, 15)}
    assert leaves == sum(8*v-grids.get(str(int(k)+1), 0) for k,v in grids.items())
    assert all(r["subfaces"] == baseline[str(l)]["interfaces"] for l,r in results.items())
    assert faces == sum(r["subfaces"] for r in results.values())
    print(json.dumps(dict(leaves=leaves, faces=faces, changed_evaluations=changes, levels=results),
                     indent=2, allow_nan=False))
