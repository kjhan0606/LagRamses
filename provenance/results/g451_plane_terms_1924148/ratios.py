"""Measure the baryon enhancement and the remaining acceleration deficit in G451."""
import json
from pathlib import Path
import sys

import numpy as np


def quantiles(x, w):
    """Weighted inverse CDF, conditional on all three medians pointing inward."""
    if len(x) == 0:
        return None
    sort = np.argsort(x)
    cdf = np.cumsum(w[sort])
    return x[sort[np.searchsorted(cdf, cdf[-1]*np.array([.1, .5, .9]))]].tolist()


def compare(v, w):
    """Measure the absolute solid angles first, then the conditional ratios."""
    if (v.shape != (2, 3, len(w), 3) or not np.isfinite(v).all()
            or not np.isfinite(w).all() or not (w > 0).all()):
        raise ValueError("Invalid sources, meshes or angular weights")
    np.testing.assert_allclose(w.sum(), 1., atol=1.e-14, rtol=0.)
    total, baryon, modified = v.transpose(1, 0, 2, 3)
    # All three fields use the same Lambda CDM gas distribution. Only
    # total contains CDM. Stable means both meshes and all azimuth sets.
    eligible = (total > 0) & (baryon > 0) & (modified > 0)
    recovered = eligible & (modified >= total)
    shortfall = eligible & (modified < total)
    raised = shortfall & (baryon < modified)
    def solid(mask):
        return float(w[mask].sum())
    def stable(mask):
        return solid(mask.all(axis=(0, 2)))
    result = dict(all_inward=stable(eligible), reaches_total=stable(recovered),
                  below_total=stable(shortfall), between_baryons_and_total=stable(raised),
                  unresolved_order=1.-stable(shortfall)-stable(recovered))
    for j, n in enumerate((256, 512)):
        use = eligible[j, :, 0]
        t, b, q = [a[j, use, 0] for a in (total, baryon, modified)]
        result[str(n)] = dict(inward=solid(use), below_total=solid(shortfall[j, :, 0]),
                              modified_over_total=quantiles(q/t, w[use]),
                              baryons_over_total=quantiles(b/t, w[use]),
                              modified_over_baryons=quantiles(q/b, w[use]))
    return result


def tests():
    w = np.array([.1, .2, .3, .4])
    v = np.broadcast_to(np.array([4., 1., 3.])[None, :, None, None], (2, 3, 4, 3)).copy()
    v[:, 2, 0] = 4.
    v[0, 2, 1, 1] = 6.
    v[:, 0, 2] = -1.
    r = compare(v, w)
    np.testing.assert_allclose([r["all_inward"], r["reaches_total"], r["below_total"],
                                r["between_baryons_and_total"], r["unresolved_order"]],
                               [.7, .1, .4, .4, .5])
    np.testing.assert_allclose(r["512"]["modified_over_total"], [.75, .75, 1.])
    assert compare(-np.ones_like(v), w)["512"]["modified_over_total"] is None
    assert quantiles(np.array([1., 7., 5.]), np.array([.35, .55, .1])) == [1., 7., 7.]


def analyse(root):
    out = []
    for stage in ("step621", "z39"):
        with np.load(root/stage/"medians.npz", allow_pickle=False) as d:
            np.testing.assert_array_equal(d["fields"][:3], ["newtonian_gas_and_cdm",
                                           "newtonian_lcdm_gas", "qumond_lcdm_gas"])
            np.testing.assert_array_equal(d["meshes"], [256, 512])
            np.testing.assert_array_equal(d["radii"], [8., 12., 16.])
            v = d["m_s2"]
            assert v.shape == (2, 2, 5, 3, 722, 3)
            for i, r in enumerate(d["radii"]):
                for cut in (slice(2, 146), slice(146, 722)):
                    w = d["weights"][cut]
                    row = compare(v[:, 0, :3, i, cut], w)
                    out.append(dict(stage=stage, centre="l", radius_kpc=float(r), normals=len(w), **row))
    return out


if __name__ == "__main__":
    assert __debug__
    tests()
    if len(sys.argv) > 1:
        print(json.dumps(analyse(Path(sys.argv[1])), indent=2, allow_nan=False))
