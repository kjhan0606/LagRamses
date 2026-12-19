"""Compare gas modes at fixed primordial realization with two GR continuations."""
import csv
import json
from pathlib import Path

import numpy as np

import peak_parent_spectra as ps
from qumond_parent_spectra import spline

epoch = {"early": 1, "late": 2}[Path("mode.txt").read_text().strip()]
norm = json.loads(Path("seed/normalization.json").read_text())
data = dict(np.load("linear/linear.npz", allow_pickle=False))
assert ps.N == 256 and ps.L == 100. and data["a"][0] == .01
select = ps.modes < 32**2
n2 = ps.modes[select]
w = ps.weights[select]
idx = np.searchsorted(data["shell"], n2)
np.testing.assert_array_equal(data["shell"][idx], n2)
k = data["k"][idx]
dk = 2*np.pi/ps.L
np.testing.assert_allclose(k, dk*np.sqrt(n2), rtol=1e-13)
# MUSIC stored the original white noise in x,y,z order. Read its exact bytes.
with Path("seed/wnoise_0008.bin").open("rb") as stream:
    np.testing.assert_array_equal(np.fromfile(stream, "<i4", 3), [ps.N]*3)
    noise = np.fromfile(stream, "<f8").reshape((ps.N,)*3)
amp = ps.modes_of(noise)[select]*ps.N**1.5
amp *= np.sqrt(norm["force_pnorm"] * dk**3 * k**norm["nspec"])
del noise


def diagnostics(x, ref, other, mask):
    weight = w[mask]

    def rms(v):
        return float(np.sqrt(weight @ (abs(v[mask])**2)))

    actual, predicted = rms(x), rms(ref)
    cross = float(weight @ (x[mask]*ref[mask].conj()).real)
    return dict(rms=actual, gr_rms=predicted, ratio=actual/predicted,
                r=cross/actual/predicted, residual=rms(x-ref)/predicted,
                gr_sensitivity=rms(other-ref)/predicted)


rows = []
checks = {}
for model, omega in (("l", .315), ("q", .0493017)):
    path = Path(model)
    info = json.loads((path/"summary.json").read_text())
    start, meta, _, _ = ps.initial(path/"ic8")
    end, speed = ps.final(path, info)
    np.testing.assert_allclose(info["saved"]["aexp"], data["a"][epoch], rtol=1.e-10)
    for key, value in (("omega_m", omega), ("omega_b", .0493017), ("h0", 67.36)):
        np.testing.assert_allclose([meta[key], info["saved"][key]], value, rtol=2e-6)
    table = np.loadtxt(Path("seed")/model/"transfer_z99.dat")
    factor = norm["factors"][model]["H_km_s_Mpc"]/(100*norm["h"])
    for j, (field, col, scale) in enumerate((("delta", 2, 1.), ("compression", 11, factor))):
        seed = amp*spline(table, col, k)*scale
        x0 = start[j][select]
        error = diagnostics(x0, seed, seed, n2 > 0)["residual"]
        print(model, field, "IC error", error, flush=True)
        assert error < 1e-5
        checks[model+"_"+field] = error
        for t, x in ((0, x0), (epoch, end[j][select])):
            fine, base = [amp*data[f"{tag}_{model}_{field}"][t, idx] for tag in ("fine", "base")]
            for left, right in ((1,4), (4,8), (8,16), (16,32), (1,32)):
                mask = (n2 >= left**2) & (n2 < right**2)
                diag = diagnostics(x, fine, base, mask)
                assert np.isfinite(list(diag.values())).all() and abs(diag["r"]) < 1+1.e-12
                rows.append(dict(model=model, field=field, epoch=t, a=data["a"][t],
                                 n_min=left, n_stop=right, modes=int(w[mask].sum()),
                                 seed_error=diagnostics(x0, seed, seed, mask)["residual"], **diag))
assert len(rows) == 40
with open("modes.csv", "x", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
Path("seed_errors.json").write_text(json.dumps(checks, allow_nan=False, indent=2)+"\n")
