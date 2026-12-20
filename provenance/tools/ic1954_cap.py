"""Bound the third-harmonic velocity difference needed to hide the predicted contrast."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize
from ic1954_beam import design, weights, opposing, rms, check

LIMITS = (.25, .5, 1., 2., 5., 10.)


def fit(y, d):
    # Profile over the first harmonic without limiting its amplitude.
    b, a = np.split(d, [10], axis=1)
    q, _ = np.linalg.qr(b)
    p = np.eye(len(y))-q@q.T
    a, target = p@a, p@y
    def amp(x):
        return np.hypot(x[:5], x[5:])
    def evaluate(x, limit):
        delta = target-a@x
        first = np.linalg.lstsq(b, y-d[:, 10:]@x, rcond=None)[0]
        check(delta, y-d@np.r_[first, x], atol=1.e-12)
        upper = rms(delta)
        unit = delta / max(np.linalg.norm(delta), 1.e-15)
        # The support function of the product of discs uses the sum
        # of the five coefficient norms. Any unit direction gives a bound.
        lower = max(0., unit@target-(limit*amp(a.T@unit).sum() if limit is not None else 0.))/np.sqrt(len(y))
        if limit is None:
            lower = None
            check(a.T@delta, 0., atol=1.e-11)
        else:
            assert amp(x).max() <= limit+1.e-11
            assert -1.e-11 <= upper-lower < 2.e-6, (limit, upper, lower)
        return dict(rms=upper, lower=lower, peak_third=amp(x).max(), peak_first=amp(first).max(),
                    third=x, first=first)
    free = np.linalg.lstsq(a, target, rcond=None)[0]
    result = {"free":evaluate(free, None), "zero":evaluate(np.zeros(10), 0.)}
    x = np.zeros(10)
    for limit in LIMITS:
        if amp(free).max() <= limit:
            x = free.copy()
        else:
            def jac(z):
                return -2*np.hstack((np.diag(z[:5]), np.diag(z[5:])))
            def loss(z):
                v = a@z-target
                return .5*(v@v), a.T@v
            res = minimize(loss, x, jac=True, method="SLSQP", constraints=dict(type="ineq",
                fun=lambda z:limit**2-amp(z)**2, jac=jac),
                options=dict(ftol=1.e-14, maxiter=1000))
            x = res.x / np.tile(np.maximum(1., amp(res.x)/limit), 2)
        result[str(limit)] = evaluate(x, limit)
    vals = [result[k]["rms"] for k in ["zero", *map(str,LIMITS), "free"]]
    assert max(np.diff(vals)) <= 2.e-6
    return result


def main(maps):
    # With an orthogonal design the answer is radial clipping at each node.
    synthetic = np.r_[np.arange(10), np.full(5, 3.), np.full(5, 4.), np.ones(25)]
    test = fit(synthetic, np.eye(45, 20))
    for limit in LIMITS:
        check(test[str(limit)]["rms"], np.sqrt((5*max(0.,5-limit)**2+25)/45), atol=2.e-6)
    cases = json.loads(Path("velocity.json").read_text())["cases"]
    records = []
    for block in cases:
        origin, geometry, n = block["label"]
        with np.load(maps/f"{origin}_{geometry}.npz") as p:
            w, xy = weights(p["xy_arcsec"].T, p["intensity"], p["rotation"], p["beam"])
        d = opposing(w@design(xy))
        for key, item in block["cases"].items():
            v = item["beam"]
            res = fit(np.array(v["values"]), d)
            check(res["zero"]["rms"], v["first"]["rms"], atol=1.e-12)
            check(res["free"]["rms"], v["first_third"]["rms"], atol=1.e-12)
            records.append(dict(label=block["label"], case=key, fits=res))
    assert len(records)==32
    for t in (10,25):
        rows = [x["fits"] for x in records if x["label"][2]==512 and x["case"].endswith(f"_{t}")]
        assert len(rows)==8
        for key in ("zero", *map(str, LIMITS), "free"):
            def bounds(name):
                v = [r[key][name] for r in rows]
                return "%.7g %.7g"%(min(v), max(v))
            print(t, key, "rms", bounds("rms"), "peak3", bounds("peak_third"), "peak1", bounds("peak_first"))
    print("max_gap", max(z["rms"]-z["lower"] for r in records for z in r["fits"].values()
                         if z["lower"] is not None))
    Path("bounded.json").write_text(json.dumps(dict(records=records,
        units="km/s in the projected field before beam convolution for coefficients, after for residuals",
        scope="One shared bound on the third-harmonic difference at each node. First harmonic free."),
        indent=2, default=lambda x:x.tolist(), allow_nan=False)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
