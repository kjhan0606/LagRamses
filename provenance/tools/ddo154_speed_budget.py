"""Bracket additive speed budgets with the previously verified pressure solver."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from ddo154_balance import kernels


def bracket(g,z,mode):
    # Eliminate radial variance in favour of measured width squared.
    s = np.sin(np.deg2rad(67.9))**2
    floor = np.r_[np.zeros(len(z)),(1-s)*z]
    a = np.column_stack((m,p/s))
    b = m@g+a@floor
    speed,err = [np.r_[rows[:,i],rows[:,i+6]] for i in (2,3)]
    mask = np.repeat({"rotation":[1,0],"width":[0,1],"both":[1,1]}[mode],len(z))

    def test(extra):
        lo = np.maximum(floor,np.maximum(0,speed-err-extra*mask)**2)
        hi = (speed+err+extra*mask)**2
        # Minimum maximum absolute window residual, with a dual lower bound.
        matrix = np.column_stack((np.vstack((a,-a)),-np.ones(2*len(b))))
        sol = linprog(np.r_[np.zeros(len(lo)),1.],A_ub=matrix,b_ub=np.r_[b,-b],
                      bounds=[*zip(lo,hi),(0,None)],method="highs")
        if not sol.success:
            raise ArithmeticError(sol.message)
        x = sol.x[:-1]
        left,right = np.split(sol.ineqlin.marginals,2)
        y = right-left
        y /= max(1.,np.linalg.norm(y,1))
        coeff = y@a
        lower = np.minimum(coeff*lo,coeff*hi).sum()-y@b
        residual = m@x[:len(z)]+p@((x[len(z):]-floor[len(z):])/s)-m@g
        if min(x-lo)<-1e-7 or min(hi-x)<-1e-7 or not np.isfinite(sol.x).all():
            raise ArithmeticError("Invalid speeds")
        if lower>1e-7:
            return False, y.tolist()
        if max(abs(residual))>1e-6:
            raise ArithmeticError("Unresolved feasibility")
        return True,np.sqrt(x).tolist()

    low,high = 0.,1.
    if test(low)[0]:
        raise ArithmeticError("Unexpected baseline")
    while not test(high)[0]:
        high *= 2
        if high>128:
            raise ArithmeticError("No feasible upper endpoint")
    while high-low>0.0001:
        mid = (low+high)/2
        if test(mid)[0]:
            high = mid
        else:
            low = mid
    return dict(low=low,high=high,dual_low=test(low)[1],speeds_high=test(high)[1])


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
            g,z = [np.array(field[k]) for k in ("gravity_v2","required_dispersion2")]
            fits = {mode:bracket(g,z,mode) for mode in ("both","rotation","width")}
            t,tr,tw = [v["high"] for v in fits.values()]
            if min(tr,tw)<t-1e-4:
                raise ArithmeticError("Nested bounds violated")
            tag = [case[k] for k in ("height_kpc","box_kpc","mesh")]+[model]
            records.append(dict(setting=tag,fits=fits))
            writer.writerow([*tag,t,tr,tw])
if len(records)!=24:
    raise ValueError("Missing fields")
Path("witness.json").write_text(json.dumps(records,allow_nan=False))
for h,model in sorted(set((v["setting"][0],v["setting"][-1]) for v in records)):
    subset = [[item["high"] for item in v["fits"].values()] for v in records
              if v["setting"][0]==h and v["setting"][-1]==model]
    if len(subset)!=4:
        raise ValueError("Missing grid")
    print(h,model,np.min(subset,axis=0),np.max(subset,axis=0))
