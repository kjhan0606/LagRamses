"""Find any mass normalization that matches both radii across all registered projections."""
import csv
from pathlib import Path
from itertools import product
import numpy as np
from scipy.optimize import linprog
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read(name):
    with Path(name+".csv").open() as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+".csv","x") as f:
        out = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


# d_i and e_i are component accelerations at the two radii for all frames and grids.
# A common positive mass vector p obeys d.p <= r*e.p and e.p <= r*d.p.
def possible(d,e,limit):
    r = 10**limit
    A = np.vstack([d-r*e,e-r*d])
    result = linprog(np.zeros(3),A_ub=A,b_ub=np.zeros(len(A)),bounds=bounds,method="highs",
                     options={"primal_feasibility_tolerance":1.e-9})
    assert result.status in (0,2)
    if not result.success:
        return None
    p = result.x
    assert np.all(d@p>0) and np.all(e@p>0)
    assert np.max(np.abs(np.log10((d@p)/(e@p)))) <= limit+1.e-7
    return p


def solve(d,e):
    x = possible(d,e,.03)
    lo,hi = 0.,np.max(np.abs(np.log10(d.sum(axis=1)/e.sum(axis=1))))
    witness = np.ones(3)
    for _ in range(16):
        mid = (lo+hi)/2
        t = possible(d,e,mid)
        if t is None:
            lo = mid
        else:
            hi = mid
            witness = t
    assert (hi<=.03)==(x is not None) or lo<=.03<=hi
    return int(x is not None),hi,lo,witness


detail, result = [], []
verts = np.array(list(product((.6,1.4),(.8,1.2),(.5,2.))))
bounds = [(.6,1.4),(.8,1.2),(.5,2.)]
assert possible(np.ones((1,3)),2*np.ones((1,3)),.03) is None
assert possible(np.array([[1.,1.,0]]),np.array([[2.,0.,0.]]),.03) is not None
for g in ("NGC1672","ESO362-G011","NGC5105","NGC4897"):
    mh = g in ("NGC1672","ESO362-G011")
    prefix = "mh" if mh else "wa"
    prof = {}
    for t in read(prefix+"_profiles"):
        if t["galaxy"]==g:
            key = (t["frame"],int(t["n"]),int(t["box"]))
            values = [float(t[k]) for k in (("stars","hi_he","co") if mh else ("star","gas"))]
            prof.setdefault(key,{})[int(t["r"])] = values if mh else values+[0.]
    assert len(prof)==(12 if g=="NGC1672" else 8)
    rows = []
    for t in read(prefix+"_scans"):
        if t["galaxy"]!=g or not (int(t["supported"]) if mh else int(t["coverage"]) and int(t["distance_pass"])):
            continue
        a,b = int(t["a"]),int(t["b"])
        d,e = [1.e11*np.array([v[r] for v in prof.values()]) for r in (a,b)]
        di,ei = [v@verts.T for v in (d,e)]
        assert min(di.min(),ei.min())>0
        signed = np.log10(di/ei)
        worst = np.abs(signed).max()
        nominal = np.max(np.abs(np.log10(d.sum(axis=1)/e.sum(axis=1))))
        np.testing.assert_allclose([worst,nominal],[float(t["box"]),float(t["nominal" if mh else "nominal_worst"])],atol=1.e-11)
        # Exact extremum over the parameter box per setup. Zero if the ratio can cross unity.
        lower = np.maximum(0,np.maximum(signed.min(axis=1),-signed.max(axis=1)))
        rows.append(dict(galaxy=g,a=a,b=b,optimistic=lower.min(),bound=lower.max(),nominal=nominal,worst=worst))
        rows[-1]["d"],rows[-1]["e"] = d,e
    best = min(t["nominal"] for t in rows)
    for t in sorted(rows,key=lambda t:t["bound"]):
        d,e = t.pop("d"),t.pop("e")
        if t["bound"] > max(.03,best)+1.e-8:
            t.update(feasible=0,upper="",lower=t["bound"],star="",gas="",co="")
        else:
            feasible,upper,lo,p = solve(d,e)
            assert upper+1.e-7>=t["bound"]
            best = min(best,upper)
            t.update(feasible=feasible,upper=upper,lower=lo,star=p[0],gas=p[1],co=p[2])
        detail.append(t)
    winner = min((t for t in rows if t["upper"]!=""),key=lambda t:t["upper"])
    assert best-min(t["lower"] for t in rows)<2.e-5
    result.append(dict(galaxy=g,pairs=len(rows),single=sum(t["optimistic"]<=.03 for t in rows),
                       feasible=sum(t["feasible"] for t in rows),optimistic=min(t["optimistic"] for t in rows),
                       best=best,nominal=min(t["nominal"] for t in rows),worst=min(t["worst"] for t in rows),
                       a=winner["a"],b=winner["b"],star=winner["star"],gas=winner["gas"],co=winner["co"]))
write("feasible",detail)
write("limits",result)
fig,ax = plt.subplots(figsize=(7.4,3.85),layout="constrained")
ax.axvspan(0,.03,color="#d6eee5")
ax.axvline(.03,color="#008372",ls="--",lw=1)
ax.text(.035,3.43,"0.03 dex",color="#007160")
for x,dy,label,color,mark in [("optimistic",.19,"Any one setup","#7f8797","o"),
                              ("best",0.,"Common mass fit","#006e66","D"),
                              ("nominal",-.19,"Fixed masses","#b14a19","s")]:
    ax.scatter([t[x] for t in result],np.arange(4)[::-1]+dy,label=label,c=color,marker=mark,s=38)
ax.set_yticks([3,2,1,0],["NGC 1672","ESO 362-G011","NGC 5105","NGC 4897"])
ax.set_ylim(-.48,4.15)
ax.set_xlim(left=0)
ax.set_xlabel(r"Smallest $|\Delta\log_{10}g_{\rm bar}|$ (dex)")
ax.legend(loc="upper right",ncol=3,frameon=False,fontsize=10,columnspacing=1,handletextpad=.3)
fig.savefig("limits.pdf")
fig.savefig("limits.png",dpi=155)
print("MASS_LIMITS_VERIFIED")
