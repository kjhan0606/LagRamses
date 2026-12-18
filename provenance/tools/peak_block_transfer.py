"""Expected child-to-parent density variance for complete L14 cubes."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid

from qumond_parent_spectra import spline

norm = json.loads(Path("music/normalization.json").read_text())
obs = json.loads(Path("blocks.json").read_text())
tables = []
for key in "ql":
    t = np.loadtxt(f"zoom/{key}/transfer_z99.dat")
    np.testing.assert_array_equal(t, np.loadtxt(f"music/{key}/transfer_z99.dat"))
    tables.append(t)
np.testing.assert_array_equal(tables[0][:, 2], tables[0][:, 6])
dx = 100 / 16384
dk = 2*np.pi/100
np.testing.assert_allclose(obs["cell_pc"], dx/norm["h"]*1e4, rtol=1e-6)


def power(k):
    q, l = [spline(t, 2, k) for t in tables]
    return norm["force_pnorm"]*k**norm["nspec"]*np.array([q*q, l*l, q*l])


def periodic(n):
    # Sum integer vectors in one octant, with signs counted on nonzero axes.
    i, j, k = np.ogrid[:n+1, :n+1, :n+1]
    r2 = i*i+j*j+k*k
    xyz = np.array(np.where((r2 > 0) & (r2 <= n*n)))
    u = dk*dx*xyz/2
    spec = power(dk*np.sqrt(r2[tuple(xyz)]))*dk**3*2**np.count_nonzero(xyz, axis=0)
    def mean2(m):
        return np.prod(np.sinc(m*u/np.pi)/np.sinc(u/np.pi), axis=0)**2
    return np.array([spec @ (mean2(m//2)-mean2(m)) for m in sizes])


def angular(m, k):
    # Isotropic average of the squared cell-centre window via all pair separations.
    s = np.arange(m)
    count = np.bincount(s*s, weights=(m-s)*np.where(s==0, 1, 2))
    pairs = np.convolve(np.convolve(count, count), count)/m**6
    assert pairs.sum() == 1
    ix = np.flatnonzero(pairs)
    return pairs[ix] @ np.sinc(np.outer(np.sqrt(ix)*dx/np.pi, k))


def predict(n):
    logk = np.linspace(np.log(dk*np.sqrt(n*n+.5)), np.log(np.pi/dx), 32769)
    k = np.exp(logk)
    p = power(k)*4*np.pi*k**3
    win = np.array([angular(m//2, k)-angular(m, k) for m in sizes])
    assert np.all(win > 0)
    integrand = p[:, None, :]*win
    low = periodic(n)
    def result(stride):
        return low + trapezoid(integrand[..., ::stride], logk[::stride], axis=-1).T
    return result(1), result(2)


sizes = (2, 4, 8, 16)
primary, half = predict(96)
alt, _ = predict(48)
scale = primary.copy()
scale[:, 2] = np.sqrt(primary[:, 0]*primary[:, 1])
quad = np.max(abs(primary-half)/scale)
match = np.max(abs(primary-alt)/scale)
assert quad < 1e-4 and match < .005, (quad, match)
rows = []
for m, (qq, ll, ql), row in zip(sizes, primary, obs["bands"][:4], strict=True):
    assert row["block_cells"] == m and qq > 0 and ll > 0 and ql**2 <= qq*ll
    rows.append(dict(cells=m, pc=row["block_pc"], rms_q=np.sqrt(qq), rms_l=np.sqrt(ll),
                     cosine=ql/np.sqrt(qq*ll), predicted_ratio=np.sqrt(qq/ll), measured_ratio=row["ratio"],
                     measured_over_prediction_q=row["rms_q"]/np.sqrt(qq),
                     measured_over_prediction_l=row["rms_l"]/np.sqrt(ll)))
print(json.dumps(dict(quad=quad, transition=match, rows=rows), indent=2, allow_nan=False))
