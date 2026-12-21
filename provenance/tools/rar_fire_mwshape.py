"""Compare thin and ideal three-dimensional models for fixed projected FIRE rings."""
import csv
from itertools import product
import numpy as np


def read(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


def save(name, rows):
    with open(name+".csv", "x", newline="") as stream:
        t = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        t.writeheader()
        t.writerows(rows)


def measure(d):
    return d[6:].mean()-d[:6].mean()


def scores(target, model):
    d = target-model
    centered = d-d.mean()
    norm = np.mean(d*d)
    np.testing.assert_allclose(np.mean(centered**2)+d.mean()**2,norm,atol=1.e-15)
    return dict(contrast=abs(measure(d)), shape=np.sqrt(np.mean(centered**2)), absolute=np.sqrt(norm))


def key(z):
    return (z["host"],int(z["inc"]),float(z["beam"]),z["geometry"],int(z["az"]))


def closer(a,b):
    return "tie" if abs(a-b) < 1.e-4 else ("native" if a < b else "Q")



catalog, details, summary = [], [], []
for j, host in enumerate(("m12i","m12f","m12m")):
    groups = {}
    for z in read(f"recovered{j}"):
        groups.setdefault(key(z), []).append(z)
    old = {(key(z),z["target"]): z for z in read(f"sky{j}")}
    assert len(groups) == 144 and len(old) == 432
    for inc,beam,geometry in product((45,60,75),(.5,1.,2.),("true","light")):
        base = dict(host=host, inc=inc, beam=beam, geometry=geometry)
        bins = {}
        for az in range(0,360,45):
            k = host,inc,beam,geometry,az
            rows = groups[k]
            r = np.array([float(z["r"]) for z in rows])
            np.testing.assert_array_equal(r,np.arange(7.25,14,.5))
            def acceleration(col):
                v = np.array([float(z[col]) for z in rows])
                assert np.isfinite(v).all() and v.min()>0.
                return np.log10(v*v/r)
            tn,tq,cn,cq,g = map(acceleration,("thin_N","thin_Q","injected_N","injected_Q","gas"))
            calibration = measure(cn-tn)
            motion = measure(g-cn)
            total = measure(g-tn)
            assert abs(calibration+motion-total)<1.e-13
            catalog.append(dict(**base,az=az, geometry_total=calibration, motion_total=motion, total=total,
                                thin_gap=measure(tn-tq), true_gap=measure(cn-cq)))
            for model,n,q in (("thin",tn,tq),("ideal",cn,cq)):
                for target,z in (("native",cn),("Q",cq),("gas",g)):
                    a,b = scores(z,n),scores(z,q)
                    if model == "thin":
                        prev = old[k,target]
                        assert prev["status"] == "ok"
                        np.testing.assert_allclose([measure(z-n),measure(z-q)],[float(prev["native"]),float(prev["Q"])],
                                                   rtol=0.,atol=1.e-13)
                        assert closer(a["contrast"],b["contrast"]) == prev["closer"]
                    for metric in a:
                        label = closer(a[metric],b[metric])
                        details.append(dict(**base,az=az,model=model,target=target,metric=metric,
                                            native=a[metric],Q=b[metric],closer=label))
                        bins.setdefault((model,metric),[]).append((target,label))
        for (model,metric), values in bins.items():
            def labels(t):
                return [name for target,name in values if target==t]
            N, Q, G = map(labels,("native","Q","gas"))
            assert len(N)==len(Q)==len(G)==8
            both = [g for n,q,g in zip(N,Q,G,strict=True) if n=="native" and q=="Q"]
            info = dict(**base, model=model, metric=metric)
            summary.append(dict(**info,native_correct=N.count("native"),native_tie=N.count("tie"),
                                Q_correct=Q.count("Q"),Q_tie=Q.count("tie"),both=len(both),
                                gas_native=G.count("native"),gas_Q=G.count("Q"),gas_tie=G.count("tie"),
                                gas_native_paired=both.count("native")))
assert len(catalog)==432 and len(details)==7776 and len(summary)==324
save("reference",catalog)
save("views",details)
save("summary",summary)
headline = []
for geo,model,metric in product(("light","true"),("thin","ideal"),("contrast","shape","absolute")):
    group = [z for z in summary if (z["geometry"],z["model"],z["metric"],z["inc"],z["beam"])==(geo,model,metric,60,1.)]
    assert len(group)==3
    counts = {s:sum(z[s] for z in group) for s in list(group[0])[6:]}
    ref = [z for z in catalog if (z["geometry"],z["inc"],z["beam"])==(geo,60,1.)]
    assert len(ref)==24
    headline.append(dict(geometry=geo,model=model,metric=metric,**counts))
save("headline",headline)
print("MW_SHAPE_VERIFIED")
