"""Separate the rotation and linewidth budgets of the fixed-field pressure fits."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from ddo154_balance import kernels


def fit(m, p, g, z, rows, mode):
    # x = squared streaming speed, radial variance, free dilation
    n = len(g)
    s = np.sin(np.deg2rad(67.9))**2
    v, e, d, f = rows[:, [2, 3, 8, 9]].T
    speed, err = np.r_[v, d], np.r_[e, f]
    base = speed**2-np.r_[np.zeros(n), (1-s)*z]
    sizes = np.r_[err*(2*speed+err), err*(2*speed-err)]
    free = np.tile(np.repeat({"both":[1,1], "rotation":[1,0], "width":[0,1]}[mode], n), 2)
    response = np.diag(np.r_[np.ones(n), np.full(n,s)])
    a = np.column_stack((np.vstack([response,-response]), -sizes*free))
    b = np.r_[base,-base]+sizes*(1-free)
    eq = np.column_stack((m,p,np.zeros(len(m))))
    rhs = m@g
    obj = np.r_[np.zeros(2*n),1.]
    result = linprog(obj, A_ub=a,b_ub=b,A_eq=eq,b_eq=rhs,method="highs")
    if not result.success:
        raise ArithmeticError(result.message)
    x = result.x
    lam, mu = result.ineqlin.marginals, result.eqlin.marginals
    dual = b@lam+rhs@mu
    rot, radial = np.split(x[:-1],2)
    width = s*radial+(1-s)*z
    residual = s*(m@rot-rhs)+p@(width-(1-s)*z)
    check = max(max(a@x-b),-min(x),max(abs(residual)),max(lam),
                max(a.T@lam+eq.T@mu-obj),abs(dual-x[-1]))
    if not np.isfinite(x).all() or not np.isfinite(check) or check>1e-6:
        raise ArithmeticError("Fit or dual replay failed")
    return dict(t=x[-1],dual=dual,check=check,rotation=np.sqrt(rot).tolist(),
                width=np.sqrt(width).tolist(),dual_box=lam.tolist(),dual_windows=mu.tolist())


rows = np.loadtxt("inputs/iorio.txt")[3:24]
np.testing.assert_array_equal(rows[:,0], np.arange(60,361,15))
gas = np.loadtxt("inputs/hi_profile_code.dat",skiprows=1)*[64.,1.]
scale = 4040*np.pi/648000
r = rows[:,0]*scale
m,p = [np.vstack(a) for a in zip(*(kernels(r,gas,r[4:17:2],w*scale) for w in (30,60)))]
records = []
with open("split.csv","x") as stream:
    writer = csv.writer(stream,lineterminator="\n")
    writer.writerow(["height","box","mesh","model","both","rotation_only","width_only"])
    for case in json.loads(Path("inputs/vertical.json").read_text())["settings"]:
        balance = case["balance"]
        np.testing.assert_allclose(r,balance["radius_kpc"],atol=1e-12,rtol=0)
        for model, field in balance["profiles"].items():
            old = balance["joint_support"][model]
            if old["inclination_deg"]!=67.9:
                raise ValueError("Changed projection")
            g,z = [np.array(field[k]) for k in ("gravity_v2","required_dispersion2")]
            fits = {mode:fit(m,p,g,z,rows,mode) for mode in ("both","rotation","width")}
            t,tr,tw = [v["t"] for v in fits.values()]
            np.testing.assert_allclose(t,old["variable_ratio"]["dilation_v2"],atol=1e-7,rtol=0)
            if t>1 and min(tr,tw)<t-1e-7:
                raise ArithmeticError("Nested bounds violated")
            tag = [case[k] for k in ("height_kpc","box_kpc","mesh")]+[model]
            records.append(dict(setting=tag,fits=fits))
            writer.writerow([*tag,t,tr,tw])
if len(records)!=24:
    raise ValueError("Missing fields")
Path("witness.json").write_text(json.dumps(records,allow_nan=False))
for h,model in sorted(set((v["setting"][0],v["setting"][-1]) for v in records)):
    subset = [[item["t"] for item in v["fits"].values()] for v in records
              if v["setting"][0]==h and v["setting"][-1]==model]
    if len(subset)!=4:
        raise ValueError("Missing grid")
    print(h,model,np.min(subset,axis=0),np.max(subset,axis=0))
print("maximum replay discrepancy",max(f["check"] for v in records for f in v["fits"].values()))
