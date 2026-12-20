"""Orthogonal tests for a circular model difference and for lack of fit in FIRE mock maps."""
import csv
import sys

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.special import ndtr
from scipy.stats import chi2, ncx2

sys.path.insert(0, ".")
from native import SI, frame, unit, write


def read(name):
    with open(name + ".csv") as stream:
        return list(csv.DictReader(stream))


def blur(image, width):
    sigma = (0.,) * (image.ndim - 2) + (width / (2.354820045 * dx),) * 2
    return gaussian_filter(image, sigma, mode="constant", truncate=4.)


n, dx = 440, .1
inc = np.pi / 3
c, s = np.cos(inc), np.sin(inc)
axis = (np.arange(n) - (n - 1) / 2) * dx
r = np.hypot(axis[:, None], axis[None, :] / c)
theta = np.arctan2(axis[None, :] / c, axis[:, None])
radii = np.array([7.75, 8.25, 9.75, 10.25])
masks = np.floor(2*r) == np.floor(2*radii)[:, None, None]
angular = np.stack([np.cos(theta), np.ones_like(r), np.sin(theta), np.cos(2*theta),
                    np.sin(2*theta), np.cos(3*theta), np.sin(3*theta)])
kernel = (angular[:, None] * masks).reshape(-1, n, n)
point = np.zeros_like(r)
point[n//2, n//2] = 1
sigma1 = np.linalg.norm(blur(point, 1.))
channel = np.sqrt(np.mean(np.arange(-100., 101., 5.)**2))
rng = np.random.default_rng(680381)
results, regressions, nulls = [], [], []
check = {(t["host"], int(t["angle"]), float(t["beam"]), float(t["radius"])): t
         for t in read("rings") if float(t["dx"]) == dx}


def geometry(beam):
    # The first-moment noise lives on the white input grid. Whitening a
    # Cholesky prefix gives the four rotation modes alone with the same covariance.
    k = blur(kernel, beam).reshape(28, -1)
    cov = k @ k.T
    transform = np.linalg.solve(np.linalg.cholesky(cov), np.eye(len(k)))
    np.testing.assert_allclose(transform @ cov @ transform.T, np.eye(len(k)), atol=1.e-8)
    return k, transform


def metrics(values, labels, tilt):
    total, q, gas, systemic, gradient = values.T
    middle = (total + q) / 2
    design = np.stack([systemic, middle] + ([gradient] if tilt else []), axis=1)
    design /= np.linalg.norm(design, axis=0)
    assert np.linalg.cond(design) < 1.e5
    basis = np.linalg.qr(design, mode="complete")[0][:, design.shape[1]:]
    signal = (q-total) @ basis
    distance = np.linalg.norm(signal)
    assert distance > 0
    direction = signal / distance
    gas_offset = (gas-middle) @ basis
    component = gas_offset @ direction
    residual = gas_offset - direction * component
    lack = np.linalg.norm(residual)
    dof = len(signal)-1
    np.testing.assert_allclose([total @ basis @ direction, q @ basis @ direction],
                               [-distance/2, distance/2], atol=1.e-10)
    # Neither the systemic velocity nor a common rescaling can move either statistic.
    np.testing.assert_allclose((gas+17*systemic+.3*middle) @ basis, gas_offset, atol=1.e-10)
    assert abs(direction @ residual) < 1.e-10
    out = dict(**labels, tilt=int(tilt), dof=dof, gap100=100*distance,
               gas_shift_in_gaps=.5 + component/distance, lack100=100*lack)
    for snr in (30, 100, 300, 1000):
        # Under fixed geometry and white Gaussian input the parallel and
        # orthogonal errors are independent. Both circular controls have
        # exactly zero mean in the orthogonal coordinates.
        accuracy = ndtr(snr*distance/2)
        p_q = ndtr(snr*component)
        if dof:
            cut = chi2.ppf(.95, dof)
            flag = ncx2.sf(cut, dof, (snr*lack)**2)
            if snr == 100 and labels["n"] == 512:
                noise = rng.normal(size=(8192, len(signal)))
                along = noise @ direction
                errors = noise - np.outer(along, direction)
                alarm = (errors**2).sum(axis=1) > cut
                sample = ((errors + snr*residual)**2).sum(axis=1) > cut
                vote = along + snr*component > 0
                rates = [alarm.mean(), sample.mean(), vote.mean(), (vote & ~sample).mean(),
                         (along < snr*distance/2).mean()]
                truth = [.05, flag, p_q, p_q*(1-flag), accuracy]
                delta = np.max(np.abs(np.subtract(rates, truth)))
                assert delta < .035
                nulls.append(dict(**labels, tilt=int(tilt), null_rate=rates[0], max_error=delta))
        else:
            # The remaining coordinate is used entirely by the model contrast.
            flag = np.nan
        results.append(dict(**out, snr=snr, accuracy=accuracy, gas_Q=p_q, gas_flag=flag,
                            gas_Q_unflagged=p_q*(1-flag)))
    return distance


operators = {b: geometry(b) for b in (1, 2)}
for host in ("m11b", "m11q", "m11c", "m11v"):
    with np.load(host+".npz", allow_pickle=False) as dat:
        gas = dat["gas"]
    normal = frame(gas, 10.)
    e = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    w = gas[:, 3] * gas[:, 7]
    table = read(host+"_fields")
    regular = {(int(t["angle"]), int(t["beam"])): int(t["regular"]) for t in read(host+"_scores")}
    for angle in range(0, 360, 45):
        pa = np.deg2rad(angle)
        X = e*np.cos(pa) + np.cross(normal, e)*np.sin(pa)
        Y = np.cross(normal, X)
        p = gas[:, :3]
        u = p @ X
        R = np.hypot(u, p @ Y)
        ii, jj = [np.floor(t/dx+n/2).astype(int) for t in (u, p @ (c*Y-s*normal))]
        assert min(ii.min(), jj.min()) >= 0 and max(ii.max(), jj.max()) < n
        def plane(t):
            return np.bincount(ii*n+jj, weights=w*t, minlength=n*n)
        flux = plane(1.)
        peak = blur(flux.reshape(n, n), 1.).max()
        native = plane(gas[:, 4:7] @ (s*Y+c*normal))
        for grid in (512, 256, 384):
            tab = [v for v in table if int(v["n"]) == grid]
            rr = np.r_[0., [float(t["R"]) for t in tab]]
            np.testing.assert_array_equal(rr, np.arange(161)/8)
            velocities = [np.sqrt(rr*np.r_[0., [float(t[k]) for t in tab]]/SI)
                          for k in ("total", "Q")]
            a, b = [s*u*np.interp(R, rr, v)/np.maximum(R, 1.e-12) for v in velocities]
            images = np.stack([plane(a), plane(b), native, flux,
                               plane(.5*(a+b)*np.log(np.maximum(R, 1.e-12)/9.))])
            for beam, (k, transform) in operators.items():
                raw = k @ images.T
                if grid == 512:
                    direct = blur(native.reshape(n, n), beam)
                    np.testing.assert_allclose((kernel * direct).sum(axis=(1, 2)), raw[:, 2],
                                               atol=1.e-5, rtol=1.e-9)
                    den = (masks * blur(flux.reshape(n, n), beam) * angular[0]**2).sum(axis=(1, 2))
                    speed = raw[:4, :3] / (s*den[:, None])
                    if host in ("m11c", "m11v"):
                        expected = [[float(check[host, angle, beam, radius][v]) for v in ("total", "Q", "gas")]
                                    for radius in radii]
                        np.testing.assert_allclose(expected, speed, atol=1.e-7, rtol=0)
                        regressions.append(dict(host=host, angle=angle, beam=beam,
                                                max_kms=np.max(np.abs(speed-expected))))
                whitened = (transform @ raw) * sigma1 / (peak * channel)
                for tilt in (False, True):
                    gaps = []
                    for count in (4, 28):
                        labels = dict(host=host, angle=angle, beam=beam, n=grid,
                                      regular=regular[angle, beam], modes=count)
                        gaps.append(metrics(whitened[:count], labels, tilt))
                    assert gaps[1]+1.e-10 >= gaps[0]
    print(host, flush=True)
assert len(results) == 3072 and len(nulls) == 192 and len(regressions) == 32
write("angles", results)
write("controls", nulls)
write("speeds", regressions)
summary = []
for host in ("m11b", "m11q", "m11c", "m11v"):
    for beam in (1, 2):
        for tilt in (0, 1):
            for count in (4, 28):
                rows = [t for t in results if t["host"] == host and t["beam"] == beam and t["tilt"] == tilt
                        and t["modes"] == count and t["snr"] == 100 and t["n"] == 512]
                assert len(rows) == 8
                vals = {k: np.median([t[k] for t in rows])
                        for k in ("accuracy", "gas_Q", "gas_flag", "gas_Q_unflagged", "gap100")}
                summary.append(dict(host=host, beam=beam, tilt=tilt, modes=count,
                                    regular=sum(t["regular"] for t in rows), **vals))
write("summary", summary)
print("FIRE_HARMONICS_VERIFIED")
