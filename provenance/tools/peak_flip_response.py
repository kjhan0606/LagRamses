"""Predict the change in gas growth under a long-mode sign reversal."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.fft import irfftn, rfftn

from g434_matched_density import grafic_density, snapshot_density
from peak_uniform_force import forces

N = 256
k = np.rint(np.fft.fftfreq(N)*N).astype(int)
z = np.arange(129)[None, None, :]
r2 = k[:, None, None]**2 + k[None, :, None]**2 + z**2
keep = (r2 >= 16) & (r2 < 64**2)
weights = np.broadcast_to(np.where(z == 0, 1., 2.), r2.shape)[keep]
shell = r2[keep]
edges = [4, 8, 16, 32, 64]
band = np.searchsorted(np.square(edges[1:]), shell, side="right")


def modes(x):
    assert x.shape == (N,)*3 and np.isfinite(x).all()
    return rfftn(x)[keep]/N**3


def power(x):
    return np.bincount(band, weights=weights*abs(x)**2)


def correlation(x, y):
    return np.bincount(band, weights=weights*(x*y.conj()).real)/np.sqrt(power(x)*power(y))


def predict(x, y, new):
    # Exclude the same conjugate pair in the original box from the fit.
    def other(v):
        return np.bincount(shell, weights=weights*v)[shell]-2*v
    denom = other(abs(x)**2)
    assert denom.min() > 0
    return new*other((x.conj()*y).real)/denom


def start(root, long_only=False):
    density, meta = grafic_density(root/"ic8/ic_deltab")
    if long_only:
        coeff=rfftn(density)
        coeff[r2>=16]=0
        density=irfftn(coeff)
    a, mpc = .01, 3.08e24
    a0 = 1.2e-8*(a*a*mpc/(meta["h0"]*1e5))**2/(a*N*meta["cell_mpc"]*mpc)
    rhs = 1.5*meta["omega_m"]*a*(density-density.mean())
    gn, gq, _, _ = forces(rhs, a0)

    def compression(g):
        return modes(sum(np.roll(v, 1, i)-np.roll(v, -1, i) for i, v in enumerate(g))*(N/2))
    return modes(density), compression(gq), compression(gn)


def growth(root, x):
    data, meta = snapshot_density(root/"output_00001/data_00001.h5")
    np.testing.assert_allclose(meta["aexp"], .020007157295234, rtol=1e-10, atol=0)
    assert json.loads((root/"summary.json").read_text())["steps"] == 621
    return modes(data)-x


q, qf, n, nf = map(Path, sys.argv[1:5])
x, fq, fn = start(q)
xf, fqf, fnf = start(qf)
factor = np.where(shell % 2, 2., -1.)
np.testing.assert_allclose(predict(fq, factor*fq, fqf), factor*fqf, rtol=1e-10, atol=1e-23)
result = dict(edges=edges, pairs=np.bincount(band, weights=weights)/2,
              initial_difference_rms=np.sqrt(power(xf-x)), initial_rms=np.sqrt(power(x)))
assert result["initial_difference_rms"][0] < 1e-6*result["initial_rms"][0]
for name, first, second, f, ff in (("Q", q, qf, fq, fqf), ("N", n, nf, fn, fnf)):
    if name == "N" and sys.argv[5] == "forecast":
        result[name] = dict(force_r=correlation(f, ff))
        continue
    y = growth(first, x)
    row = dict(force_r=correlation(f, ff), original_growth_rms=np.sqrt(power(y)),
               predicted_difference_rms=np.sqrt(power(predict(f, y, ff-f))))
    if sys.argv[5] in ("final","harmonics","evolved"):
        yf = growth(second, xf)
        odd, even = (y-yf)/2, (y+yf)/2
        avg = (power(y)+power(yf))/2
        np.testing.assert_allclose(power(odd)+power(even), avg, rtol=1e-11, atol=0)
        row.update(growth_r=correlation(y, yf), odd_fraction=power(odd)/avg,
                   difference_rms=np.sqrt(power(yf-y)), flipped_growth_rms=np.sqrt(power(yf)),
                   flipped_score=1-power(yf-predict(f, y, ff))/power(yf),
                   difference_score=1-power(yf-y-predict(f, y, ff-f))/power(yf-y))
        if name=="Q" and sys.argv[5]=="harmonics":
            _,gl,nl=start(q,True)
            _,glf,nlf=start(qf,True)
            assert max(power(nl)/power(fn))<1e-12 and max(power(nlf)/power(fnf))<1e-12
            row["long_sign_error"]=np.sqrt(power(gl+glf)/power(gl))
            assert max(row["long_sign_error"])<1e-5
            # Fit once on the full original field. Keep the transfer fixed
            # as the change is split into generated and residual modes.
            full=predict(f,y,ff-f)
            generated=predict(f,y,glf-gl)
            mixed=predict(f,y,(ff-glf)-(f-gl))
            assert max(power(full-generated-mixed)/power(full))<1e-20
            delta=yf-y
            def score(p):
                return 1-power(delta-p)/power(delta)
            row.update(generated_score=score(generated),mixed_score=score(mixed),
                       generated_r=correlation(delta,generated),mixed_r=correlation(delta,mixed),
                       mixed_to_full_rms=np.sqrt(power(mixed)/power(full)))
        if sys.argv[5]=="evolved" and (name=="Q" or len(sys.argv)==10):
            # No fitted amplitude. Compare the signed differences of four
            # evolved fields at the same epoch, subtracting each IC first.
            plus, minus = map(Path, sys.argv[6:8] if name=="Q" else sys.argv[8:10])
            from scipy.io import FortranFile
            for field in ("ic_deltab","ic_velbx","ic_velby","ic_velbz"):
                with FortranFile(plus/"ic8"/field) as a, FortranFile(minus/"ic8"/field) as b:
                    np.testing.assert_array_equal(a.read_record(np.uint8),b.read_record(np.uint8))
                    for _ in range(N):
                        np.testing.assert_array_equal(a.read_reals("<f4"),-b.read_reals("<f4"))
            xl=modes(grafic_density(plus/"ic8/ic_deltab")[0])
            xm=modes(grafic_density(minus/"ic8/ic_deltab")[0])
            np.testing.assert_array_equal(xm,-xl)
            yp,ym=growth(plus,xl),growth(minus,xm)
            delta,generated=yf-y,ym-yp
            assert np.all(power(generated)>0)
            residual=delta-generated
            row.update(long_growth_r=correlation(yp,ym),
                       evolved_score=1-power(residual)/power(delta),
                       evolved_r=correlation(delta,generated),
                       evolved_amplitude_ratio=np.sqrt(power(generated)/power(delta)),
                       rounding_to_growth=np.sqrt(power(xm-xl)/power(generated)),
                       residual_r=correlation(y-yp,yf-ym),
                       residual_rms=np.sqrt(power(residual)))
    result[name] = row
print(json.dumps(result, default=lambda v: v.tolist(), indent=2, allow_nan=False))
