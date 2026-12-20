"""DDO 154. A linear contrast that removes a common speed scale exactly."""
import csv
import json

import numpy as np


def read(name):
    return np.genfromtxt(name+".csv", names=True, delimiter=",", dtype=None, encoding="utf8")


def estimator(cov, model, window):
    p = model[window]
    w = np.linalg.solve(cov[np.ix_(window,window)], p)
    result = np.zeros_like(model)
    result[window] = w/(p@w)
    np.testing.assert_allclose(result@model, 1.)
    return result


data = read("residuals")
checks = read("tests")
Q = data[(data["model"]=="Q") & (data["mpc"]==4.04)]
out = []
for mesh, h, ml, edge in sorted(set(zip(Q["mesh"], Q["h"], Q["ml"], Q["edge"]))):
    t = Q[(Q["mesh"]==mesh)&(Q["h"]==h)&(Q["ml"]==ml)&(Q["edge"]==edge)]
    a, p, y, e = t["angle"], t["speed"], t["vc"], t["ec"]
    np.testing.assert_array_equal(a, np.arange(60,391,30))
    r = a*(4040*np.pi/648000)
    for covname, C in (("diagonal", np.diag(e**2)),
                        ("exp1", np.outer(e,e)*np.exp(-abs(r[:,None]-r)))):
        for label, mask in (("equal",np.eye(12)),("gls",C)):
            A = np.stack([estimator(mask,p,i) for i in (a<150,a>270)])
            coef = A@y
            w = A[0]-A[1]
            np.testing.assert_allclose(w@p, 0., atol=1.e-13)
            np.testing.assert_allclose(w@(y+2*p), w@y, atol=1.e-13)
            S = A@C@A.T
            err = np.sqrt(w@C@w)
            np.testing.assert_allclose(err**2,S[0,0]+S[1,1]-2*S[0,1])
            if covname=="diagonal" and edge!="cut":
                for i,side in enumerate(("inner","outer")):
                    old = checks[(checks["mpc"]==4.04)&(checks["mesh"]==mesh)&(checks["h"]==h)
                                 &(checks["ml"]==ml)&(checks["edge"]==edge)&(checks["side"]==side)
                                 &(checks["weight"]==("equal" if label=="equal" else "quoted"))]
                    assert len(old)==1
                    np.testing.assert_allclose(coef[i]**2*4.04,old["Q_distance"][0],atol=1.e-10)
            out.append(dict(mesh=int(mesh),h=h,ml=ml,edge=str(edge),cov=covname,weight=label,
                            inner=coef[0],outer=coef[1],delta=w@y,err=err,z=(w@y)/err,
                            cross_cov=S[0,1],D_inner=4.04*coef[0]**2,D_outer=4.04*coef[1]**2))
assert len(out)==144
with open("contrasts.csv","x") as f:
    w = csv.DictWriter(f,list(out[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(out)
report = {}
for cov in ("diagonal","exp1"):
    for weight in ("equal","gls"):
        rows = [x for x in out if x["mesh"]==1024 and x["edge"]!="cut"
                and x["cov"]==cov and x["weight"]==weight]
        assert len(rows)==12
        report[cov+"_"+weight] = {k:[min(x[k] for x in rows),max(x[k] for x in rows)]
                                  for k in ("delta","err","z")}
print(json.dumps(report,indent=2,allow_nan=False))
