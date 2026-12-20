"""Can other FIRE-2 hosts predict the outer circular-velocity slope of an omitted host?"""
import csv
from itertools import permutations

import numpy as np


def read(label):
    with open(label+".csv") as f:
        return list(csv.DictReader(f))


def save(label, rows):
    with open(label+".csv", "x", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def slope(v):
    # Direct least squares in log speed. A constant speed gives zero.
    return np.log10(v) @ trend


def speed(g):
    assert np.all(g > 0)
    return np.sqrt(g*radii/SI)


def predict(baryons, donors):
    # Only the baryonic acceleration of the omitted host enters this function.
    assert np.all(donors > 0) and donors.shape[1] == len(radii)
    return baryons+np.exp(np.mean(np.log(donors), axis=0))


def score(v, truth):
    res = np.log10(v/truth)
    y = slope(v)-slope(truth)
    shape = res-res.mean()-y*x
    np.testing.assert_allclose([shape.sum(), x@shape], 0., atol=1.e-12)
    return dict(beta=slope(v), delta=y, offset=res.mean(), shape=np.sqrt(np.mean(shape**2)),
                speed_rms=np.sqrt(np.mean((v-truth)**2)))


def describe(rows, labels):
    ds = np.array([t["delta"] for t in rows])
    return dict(**labels, count=len(rows), bias=np.mean(ds), beta_rms=np.sqrt(np.mean(ds**2)),
                mae=np.mean(abs(ds)), median=np.median(abs(ds)), maximum=max(abs(ds)),
                shape_rms_dex=np.sqrt(np.mean([t["shape"]**2 for t in rows])),
                speed_rms=np.sqrt(np.mean([t["speed_rms"]**2 for t in rows])))


SI = 1.e6/3.0856775814913673e19
catalogue = read("radii")
hosts = sorted({t["host"] for t in catalogue})
core = [h for h in hosts if h not in ("m11c","m11v")]
assert len(hosts)==8 and len(core)==6
fields = {}
for name in ("core","m11q","m11c","m11v"):
    for t in read(name):
        key = (t.get("halo",name),float(t.get("R",t.get("radius"))),int(t["n"]))
        assert key not in fields
        fields[key] = np.array([float(t[k]) for k in ("bar","total","Q")])
radii = np.arange(7.25,10.,.5)
eligible = {(t["host"],float(t["r"])) for t in catalogue if int(t["eligible"]) and float(t["r"])>7}
assert eligible == {(h,r) for h in hosts for r in radii} | {(h,10.25) for h in hosts if h!="m11i"}
for t in catalogue:
    np.testing.assert_allclose(fields[t["host"],float(t["r"]),512],
                               [float(t[k]) for k in ("bar","total","Q")], rtol=1.e-12, atol=0.)
x = np.log10(radii)
x -= x.mean()
trend = x / (x@x)
np.testing.assert_allclose([slope(radii**1.3), slope(41/radii), slope(np.ones(6))], [1.3,-1.,0.], atol=1.e-13)
models, byhost, summary, curves, permutations_out, donors_out = [], [], [], [], [], []
for grid in (512,256,384):
    f = {h:np.array([fields[h,r,grid] for r in radii]).T for h in hosts}
    for pool, train, test in (("all",hosts,hosts), ("core",core,core), ("transfer",core,["m11c","m11v"])):
        labels = dict(n=grid, pool=pool)
        forecasts = []
        for target in test:
            other = [h for h in train if h!=target]
            assert target not in other and len(other) in (5,6,7)
            dark = np.stack([f[h][1]-f[h][0] for h in other])
            bar = f[target][0]
            predicted = predict(bar,dark)
            donor_total = np.exp(np.mean([np.log(f[h][1]) for h in other],axis=0))
            np.testing.assert_allclose(predict(bar, dark[::-1]), predicted, rtol=1.e-13,atol=0.)
            empirical = bar/(-np.expm1(-np.sqrt(bar/1.2e-10)))
            forecasts.append((target,other,dark,predicted,donor_total,empirical))
        # Access each target's total force only for scoring its own predictions.
        for h, other, dark, pred, donor_total, empirical in forecasts:
            bar, total, q = f[h]
            v, vq, vp = map(speed, (total,q,pred))
            beta = slope(v)
            np.testing.assert_allclose(2*beta-1, slope(total), atol=2.e-13)
            estimate = np.array([slope(speed(bar+dm)) for dm in dark])
            no_shape = slope(speed(donor_total))
            for name, b in zip(other,estimate):
                donors_out.append(dict(**labels, host=h, donor=name, beta=b))
            # A flat-speed curve has no predicted amplitude. Give it the
            # training mean speed at the pivot only for the absolute-speed table.
            flat = np.full_like(v, np.exp(np.log(speed(donor_total)).mean()))
            for method, curve in (("hybrid",vp),("mean_total",speed(donor_total)),("flat",flat),
                                  ("empirical",speed(empirical)),("Q",vq)):
                models.append(dict(**labels, host=h, model=method, true_beta=beta, **score(curve,v)))
            for r, truth, b, u, t, d in zip(radii,v,bar,vp,vq,empirical):
                curves.append(dict(**labels, host=h, r=r, bar=b, speed=truth, predicted=u, Q=t,
                                   empirical=np.sqrt(d*r/SI)))
            byhost.append(dict(**labels,host=h, donors=len(other), beta=beta, acc_slope=2*beta-1,
                               predicted=slope(vp), mean_total=no_shape, Q=slope(vq), empirical=slope(speed(empirical)),
                               low=estimate.min(), high=estimate.max(), scatter=estimate.std(ddof=1),
                               closer_hybrid=int(abs(beta-slope(vp))<abs(beta-slope(vq))),
                               Q_inside=int(estimate.min()<=slope(vq)<=estimate.max()),
                               truth_inside=int(estimate.min()<=beta<=estimate.max())))
        for method in ("hybrid","mean_total","flat","empirical","Q"):
            group = [t for t in models if t["n"]==grid and t["pool"]==pool and t["model"]==method]
            assert len(group) == len(test)
            summary.append(describe(group,dict(**labels, model=method)))
        if pool=="transfer":
            continue
        # Fix the training dark profiles and permute only the assignment
        # of baryon profiles. This is a descriptive control on this library.
        loss = np.array([[(slope(speed(predict(f[k][0],d)))-slope(speed(f[h][1])))**2 for k in train]
                         for h,_,d,*_ in forecasts])
        order = np.array(list(permutations(range(len(train)))))
        errors = np.sqrt(np.mean(loss[np.arange(len(train)),order],axis=1))
        baseline = next(t for t in summary if t["n"]==grid and t["pool"]==pool and t["model"]=="hybrid")
        np.testing.assert_allclose(errors[0],baseline["beta_rms"],atol=1.e-12)
        permutations_out.append(dict(**labels,assignments=len(errors),original=errors[0], median=np.median(errors),
                                     fraction_at_least_as_good=np.mean(errors<=errors[0]+1.e-12)))
for name, rows in (("results",byhost),("methods",models),("summary",summary),("curves",curves),
                   ("shuffles",permutations_out),("donors",donors_out)):
    save(name,rows)
print("FIRE_DONORS_VERIFIED")
