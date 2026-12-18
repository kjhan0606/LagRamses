"""Long-wave sensitivity of the initial force in independent Gaussian boxes."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.fft import irfftn, rfftn

from peak_uniform_force import forces
from qumond_parent_spectra import spline

n = 256
meta = json.loads(Path("music/normalization.json").read_text())
assert (meta["redshift"], meta["omega_m"], meta["h"]) == (99, .0493017, .6736)
freq = np.rint(n*np.fft.fftfreq(n)).astype(int)
sq = freq[:, None, None]**2 + freq[None, :, None]**2 + np.arange(129)**2
low = (sq > 0) & (sq < 16)
select = (sq >= 16) & (sq < 256)
w = np.where(np.nonzero(select)[2] == 0, 1., 2.)
band = (sq[select] >= 64).astype(int)
assert list(np.bincount(band, weights=w)) == [1852, 14968]
fund = 2*np.pi/100
k = fund*np.sqrt(np.arange(1, sq.max()+1))
amp = np.sqrt(meta["force_pnorm"]*fund**3*k**meta["nspec"])
tf = amp*spline(np.loadtxt("music/q/transfer_z99.dat"), 2, k)
transfer = tf[sq-1]
transfer[0, 0, 0] = 0
transfer[128, :, :] = transfer[:, 128, :] = transfer[:, :, 128] = 0
a = .01
a0 = 1.2e-8*(a*a*3.08e24/(67.36*1e5))**2/(a*100/.6736*3.08e24)


def draw(seed, stream):
    rng = np.random.default_rng([20261218, stream, seed])
    return rfftn(rng.standard_normal((n,)*3))*n**1.5*transfer


def field(ft):
    rhs = 1.5*meta["omega_m"]*a*irfftn(ft)
    gn, gq, _, _ = forces(rhs, a0)
    def convergence(g):
        return rfftn(sum(np.roll(v, 1, i)-np.roll(v, -1, i)
                         for i, v in enumerate(g))*(n/2), norm="forward")[select]
    return convergence(gn), convergence(gq)


def power(x):
    return np.bincount(band, weights=w*abs(x)**2)


def one(seed):
    orig = draw(seed, 293)
    nx, x = field(orig)
    out = dict(seed=seed)
    for name, modes in (("reverse", -orig[low]), ("redraw", draw(seed, 90317)[low])):
        ft = orig.copy()
        ft[low] = modes
        np.testing.assert_array_equal(ft[select], orig[select])
        ny, y = field(ft)
        error = np.sqrt(power(ny-nx)/power(nx))
        assert max(error) < 1e-7
        cross = np.bincount(band, weights=w*(x.conj()*y).real)
        corr = cross/np.sqrt(power(x)*power(y))
        assert max(abs(corr)) <= 1+1e-12
        out[name] = dict(r=corr, newton_error=error, diff=power(x-y), total=power(x)+power(y))
    print(seed, out["reverse"]["r"], out["redraw"]["r"], flush=True)
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as pool:
        pilot, *rows = pool.map(one, [0, *range(8, 24)])
    reference = json.loads(Path("forecast.json").read_text())["Q"]["force_r"][:2]
    np.testing.assert_allclose(pilot["reverse"]["r"], reference, rtol=0, atol=1e-5)
    summary = {}
    for name in ("reverse", "redraw"):
        r = np.array([row[name]["r"] for row in rows])
        num = np.array([row[name]["diff"] for row in rows])
        den = np.array([row[name]["total"] for row in rows])
        pooled = num.sum(0)/den.sum(0)
        jack = (num.sum(0)-num)/(den.sum(0)-den)
        summary[name] = dict(r_min=r.min(0), r_median=np.median(r, axis=0), r_max=r.max(0),
                             negative=(r<0).sum(0), pooled_ratio=pooled,
                             jackknife_se=np.sqrt((len(r)-1)*jack.var(0)),
                             newton_max=np.max([row[name]["newton_error"] for row in rows], axis=0))
    Path("summary.json").write_text(json.dumps(dict(summary=summary, pilot=pilot, rows=rows),
                                               default=lambda v: v.tolist(), indent=2, allow_nan=False)+"\n")
