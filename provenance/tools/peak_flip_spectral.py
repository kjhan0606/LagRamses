"""Compare finite-volume acceleration convergence with a padded Fourier QUMOND source."""
import json
from pathlib import Path

import numpy as np
from scipy.fft import irfftn, rfftn

from g434_matched_density import grafic_density
from peak_uniform_force import forces

n = 256
k = np.rint(np.fft.fftfreq(n)*n).astype(int)
axes = (k[:, None, None], k[None, :, None], np.arange(129)[None, None, :])
sq = sum(v*v for v in axes)
mask = (sq >= 16) & (sq < 64**2)
shell = np.searchsorted([64, 256, 1024], sq[mask], side="right")
w = np.where(np.nonzero(mask)[2] == 0, 1., 2.)
assert list(np.bincount(shell, weights=w)) == [1852, 14968, 119988, 960852]


def power(v):
    return np.bincount(shell, weights=w*abs(v)**2)


def compare(x, y):
    cross = np.bincount(shell, weights=w*(x.conj()*y).real)
    return dict(r=cross/np.sqrt(power(x)*power(y)), rms_ratio=np.sqrt(power(y)/power(x)),
                fractional_change=np.sqrt(power(y-x)/power(x)))


def spectral(source, a0, size):
    # Common origin at the first native sample. Suppress Nyquist planes
    # whose sine/cosine split is ambiguous when interpolating real fields.
    coeff = rfftn(source, norm="forward")
    coeff[128, :, :] = coeff[:, 128, :] = coeff[:, :, 128] = 0
    coeff[0, 0, 0] = 0
    potential = -coeff/(4*np.pi**2*np.maximum(sq, 1))
    block = np.ix_(k % size, k % size, np.arange(129))
    grad = []
    for v in axes:
        buf = np.zeros((size, size, size//2+1), complex)
        buf[block] = (2j*np.pi*v)*potential
        grad.append(irfftn(buf, norm="forward", overwrite_x=True))
        del buf
    norm = np.sqrt(sum(g*g for g in grad))
    # nu = 1/2 + sqrt(1/4 + a0 / |grad phi_N|)
    nu = .5 + np.sqrt(.25 + np.divide(a0, norm, out=np.zeros_like(norm), where=norm>0))
    del norm
    loc = np.nonzero(mask)
    pick = (k[loc[0]] % size, k[loc[1]] % size, loc[2])
    def divergence(factor):
        return sum((2j*np.pi*np.broadcast_to(v, sq.shape)[mask]) *
                   rfftn(g*factor, norm="forward", overwrite_x=True)[pick]
                   for v, g in zip(axes, grad, strict=True))
    # Check the linear Poisson identity at each padding size.
    linear = divergence(1.)
    assert max(compare(coeff[mask], linear)["fractional_change"]) < 1e-7
    return divergence(nu)


out = {}
samples = []
for name in ("original", "flip"):
    d, meta = grafic_density(Path(name)/"ic8/ic_deltab")
    a = .01
    a0 = 1.2e-8*(a*a*3.08e24/(meta["h0"]*1e5))**2/(a*n*meta["cell_mpc"]*3.08e24)
    rhs = 1.5*meta["omega_m"]*a*(d-d.mean())
    g = forces(rhs, a0)[1]
    fv = rfftn(sum(np.roll(v, 1, i)-np.roll(v, -1, i) for i, v in enumerate(g))*128,
               norm="forward")[mask]
    del g
    vals = {"fv": fv}
    for size in (256, 384, 512):
        vals[str(size)] = spectral(rhs, a0, size)
    samples.append(vals)
    out[name] = {key: compare(vals["512"], val) for key, val in vals.items() if key != "512"}
out["reversal"] = {key: compare(samples[0][key], samples[1][key]) for key in samples[0]}
reference = json.loads(Path("forecast.json").read_text())["Q"]["force_r"]
np.testing.assert_allclose(out["reversal"]["fv"]["r"], reference, rtol=1e-10)
print(json.dumps(out, default=lambda v: v.tolist(), indent=2, allow_nan=False))
