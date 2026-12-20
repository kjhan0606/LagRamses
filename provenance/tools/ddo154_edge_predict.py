"""Predict the middle of the rotation curve from either end, using one fitted coefficient."""
import csv
import json
import numpy as np
from scipy.optimize import brentq


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def load(name):
    return np.genfromtxt(name+".csv", names=True, delimiter=",", dtype=None, encoding="utf8")


def fit(fixed, varying, observed, weights):
    # Derivative of sum w (sqrt(fixed + beta*varying) - v)^2 is monotone.
    assert np.all(varying>0) and np.all(fixed>=0) and np.all(observed>0)
    def grad(beta):
        return (weights*varying)@(1-observed/np.sqrt(fixed+beta*varying))
    lo = 1.e-12
    assert grad(lo)<0 and grad(16)>0
    b = brentq(grad, lo, 16, xtol=1.e-13)
    assert grad(b-1.e-8)<0<grad(b+1.e-8)
    return b


def rms(d):
    return np.sqrt(np.mean(d**2))


raw = load("residuals")
stats = load("metrics")
a = np.arange(60,391,30)
inner = a<150
outer = a>270
middle = ~(inner|outer)
assert [sum(m) for m in (inner,middle,outer)]==[3,5,4]
u = lambda v: v[[6,7]]-np.sqrt(a[[6,7]]/a[[3,4]])*v[[3,4]]
tests, predictions = [], []
for t in stats:
    if t["model"]!="plane114_104" or t["edge"]=="cut":
        continue
    base = {k:t[k].item() for k in ("mpc","mesh","h","ml","edge")}
    pick = np.logical_and.reduce([raw[k]==value for k, value in base.items()])
    p, q = [raw[pick&(raw["model"]==name)] for name in ("plane114_104","Q")]
    np.testing.assert_array_equal(p["angle"], a)
    for k in ("angle","vb","vc","ec"):
        np.testing.assert_array_equal(p[k], q[k])
    y = p["vc"]
    v2 = p["vb"]**2
    dm = p["speed"]**2-v2
    np.testing.assert_allclose(rms(p["speed"]-y), t["rms"])
    for side, train, far in [("inner",inner,outer),("outer",outer,inner)]:
        for wt, w in [("equal",np.ones(12)),("quoted",1/p["ec"]**2)]:
            b = fit(v2[train], dm[train], y[train], w[train])
            c = fit(np.zeros(sum(train)), q["speed"][train]**2, y[train], w[train])
            s = q["speed"][train]
            np.testing.assert_allclose(np.sqrt(c), (s*w[train])@y[train]/((s*w[train])@s))
            m = np.sqrt(v2+b*dm)
            z = np.sqrt(c)*q["speed"]
            # The distance interpretation applies only under the stated homologous scaling.
            allowed = np.sqrt(np.clip(c,3.7/t["mpc"],4.04/t["mpc"]))*q["speed"]
            row = dict(**base, side=side, weight=wt, halo_factor=b, Q_distance=c*t["mpc"])
            for key, pred in (("halo",m),("Q",z),("Q_limited",allowed),
                              ("halo_raw",p["speed"]),("Q_raw",q["speed"])):
                d = pred-y
                for label, mask in (("train",train),("middle",middle),("far",far),("test",~train)):
                    row[key+"_"+label] = rms(d[mask])
                row[key+"_U1"], row[key+"_U2"] = u(pred)
            tests.append(row)
            for j in np.where(~train)[0]:
                predictions.append(dict(**base, side=side, weight=wt, angle=a[j], obs=y[j],
                                        halo=m[j], Q=z[j], Q_limited=allowed[j]))
assert len(tests)==192 and len(predictions)==1632
write("tests",tests)
write("predictions",predictions)
def span(v):
    return [min(v),max(v)]
report = {}
for side in ("inner","outer"):
    for wt in ("equal","quoted"):
        cases = [t for t in tests if t["mesh"]==1024 and t["side"]==side and t["weight"]==wt]
        assert len(cases)==24
        info = {key:span([t[key] for t in cases]) for key in
                ("halo_factor","Q_distance","halo_middle","Q_middle","halo_test","Q_test","halo_far","Q_far")}
        for key in ("middle","far","test"):
            gaps = [t["halo_"+key]-t["Q_"+key] for t in cases]
            info[key+"_gap"] = span(gaps)
            info[key+"_halo_lower"] = sum(int(x<0) for x in gaps)
        report[side+"_"+wt] = info
print(json.dumps(report,indent=2,allow_nan=False))
