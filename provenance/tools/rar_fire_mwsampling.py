"""Identify sampling losses and constrain the mass coefficients of the nominal matches."""
import csv
import sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.optimize import linprog


def save(name, rows):
    with open(name+".csv","x", newline="") as f:
        table = csv.DictWriter(f, rows[0], lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


catalog = {z["name"]:z for z in read("coverage")}
pairs = [(z["name"],z["host"]) for z in read("fits")
         if float(z["tol"]) == .05 and z["sample"] == "main" and int(z["possible"])]
assert len(pairs)==7 and len(set(x[0] for x in pairs))==3
sim = {}
for j, host in enumerate(("m12i", "m12f", "m12m")):
    data = np.genfromtxt(f"ref{j}.csv", names=True, delimiter=",", dtype=None, encoding="utf8")
    sim[host] = data[data["n"]==512]
bounds = np.array([(.8,1.2),(.3,.7),(.5,.9)])
nom = np.array([1.,.5,.7])
half = np.array([.2,.2,.2])
SI = 1.e6/3.0856775814913673e19


def region(rr):
    reason = []
    for lo,hi in ((7,10),(10,14)):
        v = rr[(rr>=lo)&(rr<hi)]
        if len(v)<2:
            reason.append(f"{lo}_count")
            continue
        if v[0]-lo > 1:
            reason.append(f"{lo}_start")
        if hi-v[-1] > 1:
            reason.append(f"{lo}_end")
        if np.diff(v).max() > 1.5:
            reason.append(f"{lo}_gap")
    return "|".join(reason) or "ok"


def check_mass(A):
    C = np.vstack([A,-A])
    u = np.repeat([10**.05, -10**(-.05)], len(A))
    arg = dict(A_ub=C,b_ub=u,bounds=bounds,method="highs")
    test = linprog(np.zeros(3), **arg)
    if test.status==2:
        return dict(possible=0, min_change="", gas_lo="",gas_hi="",disc_lo="",disc_hi="",bulge_lo="",bulge_hi="")
    assert test.success
    # Smallest fraction of all three half-widths needed together.
    eye = np.eye(3)
    mats = np.vstack([np.column_stack((C,np.zeros(len(u)))),
                      np.column_stack((eye,-half)), np.column_stack((-eye,-half))])
    fit = linprog([0.,0.,0.,1.], A_ub=mats, b_ub=np.r_[u,nom,-nom], bounds=[*bounds,(0.,1.)],method="highs")
    assert fit.success and np.max(abs(np.log10(A@fit.x[:3])))<=.050001
    ans = dict(possible=1,min_change=fit.x[-1])
    for axis,label in zip(eye,("gas","disc","bulge")):
        for sign,side in ((1,"lo"),(-1,"hi")):
            opt = linprog(sign*axis,**arg)
            assert opt.success and np.max(abs(np.log10(A@opt.x)))<=.050001
            ans[label+"_"+side] = sign*opt.fun
    return ans


limits, sampling = [], []
with ZipFile(Path(sys.argv[1])/"data/sparc/Rotmod_LTG_official.zip") as z:
    for name in sorted(set(x[0] for x in pairs)):
        d, err = [float(catalog[name][k]) for k in ("d","err")]
        item, = [k for k in z.namelist() if Path(k).name==name+"_rotmod.dat"]
        with z.open(item) as stream:
            t = np.loadtxt(stream,usecols=(0,3,4,5),ndmin=2)
        r, v = t[:,0], t[:,1:]
        comp = SI*v*abs(v)/r[:,None]
        parts = {}
        for label, scale in (("nominal",1.), ("low",1-err/d),("high",1+err/d)):
            rr = r*scale
            m = (rr>=7)&(rr<14)
            assert m.any()
            lo = rr[m & (rr<10)]
            hi = rr[m & (rr>=10)]
            sampling.append(dict(name=name, sample=label, distance=scale*d, reason=region(rr),
                                 inner=" ".join(f"{x:.4f}" for x in lo),outer=" ".join(f"{x:.4f}" for x in hi)))
            for obj,host in pairs:
                if name!=obj:
                    continue
                t0 = sim[host]
                A = comp[m]/np.interp(rr[m], t0["r"], t0["bar"])[:,None]
                parts.setdefault(host,[]).append(A)
                result = check_mass(A)
                assert label!="nominal" or (result["possible"] and region(rr)=="ok")
                limits.append(dict(name=name, host=host, sample=label, **result))
        for host, matrices in parts.items():
            limits.append(dict(name=name, host=host, sample="combined", **check_mass(np.vstack(matrices))))
save("limits",limits)
save("sampling",sampling)
print("MW_SAMPLING_VERIFIED")
