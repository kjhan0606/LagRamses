"""Separate speed and uncertainty effects on the frozen DDO 154 contrasts."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

root = Path("provenance/results")
data = json.loads((root/"ddo154_force_grid_1749719/bends.json").read_text())
with open(root/"ddo154_observed_1778230/rings.csv") as stream:
    rows = [r for r in csv.DictReader(stream) if float(r["height_kpc"]) == .2
            and 120 <= int(r["angle_arcsec"]) <= 300]
with open(root/"rar_pilot_algebraic_1778919/joint.csv") as stream:
    prior = list(csv.DictReader(stream))
assert [int(r["angle_arcsec"]) for r in rows] == list(range(120,301,30))
radii = [float(r["radius_kpc"]) for r in rows]
w = np.zeros((2,7))
cb = np.zeros((2,7))
for i, row in enumerate(data["settings"][0]["bends"]["scan"]):
    if row["tolerance_dex"] == .05:
        pairs = row["pairs"]
assert len(pairs) == 2
for i,p in enumerate(pairs):
    o = p["observation"]
    for r,b,v,e in zip(o["radii_kpc"],o["weights"],o["v_km_s"],o["errors_km_s"],strict=True):
        j = radii.index(r)
        assert cb[:,j].tolist() in ([0,0],[v,e])
        cb[:,j] = v,e
        w[i,j] = b
assert np.linalg.matrix_rank(w)==2 and np.all(cb>0)
records = {"CB":cb}
for name in ("rotation","circular"):
    records[name] = np.array([[float(row[name+k]) for row in rows] for k in ("_kms","_error_kms")])
# The image of a box in two dimensions has edges parallel to the generators.
# Check all supporting normals, then verify feasibility independently by LP.
normals = np.column_stack((-w[1],w[0]))
proj = normals@w

def minimum_box(delta,v,e):
    def bounds(t):
        return 2*np.log10(1-t*e/v),2*np.log10(1+t*e/v)
    def fits(t):
        lo,hi = bounds(t)
        a = normals@delta
        return np.all((a >= np.minimum(proj*lo,proj*hi).sum(1)) &
                      (a <= np.maximum(proj*lo,proj*hi).sum(1)))
    left,right = 0.,.99*min(v/e)
    assert fits(right)
    for _ in range(48):
        mid = (left+right)/2
        if fits(mid):
            right = mid
        else:
            left = mid
    assert not fits(left) and fits(right)
    lo,hi = bounds(right+1e-7)
    sol = linprog(np.zeros(7),A_eq=w,b_eq=delta,bounds=list(zip(lo,hi)),method="highs",
                  options={"primal_feasibility_tolerance":1e-10})
    assert sol.success
    np.testing.assert_allclose(w@sol.x,delta,atol=1e-9,rtol=0)
    assert np.max(abs(v*(10**(sol.x/2)-1)/e)) <= right+2e-7
    return right

out = []
for h in (.2,.65):
    sel, = [s for s in data["settings"] if (s["height_kpc"],s["box_kpc"],s["mesh"])==(h,64,1024)]
    scan, = [s for s in sel["bends"]["scan"] if s["tolerance_dex"] == .05]
    assert [p["observation"] for p in pairs]==[p["observation"] for p in scan["pairs"]]
    q = np.array([p["qumond_dex"] for p in scan["pairs"]])
    n = np.array([p["nfw_dex"] for p in scan["pairs"]])
    assert n.shape==(2,18)
    for a,b in (("CB","CB"),("rotation","CB"),("CB","rotation"),("rotation","rotation"),
                ("circular","CB"),("CB","circular"),("circular","circular")):
        v,e = records[a][0],records[b][1]
        F = w*(2*e/(v*np.log(10)))
        L = np.linalg.cholesky(F@F.T)
        def D(x):
            return np.linalg.norm(np.linalg.solve(L,x),axis=0)
        obs = 2*w@np.log10(v)
        gap = D(q[:,None]-n)
        oq,on = D(q-obs),D(n-obs[:,None])
        if a==b:
            label = "DDO154" if a=="CB" else "DDO154_Iorio_"+a
            ref, = [x for x in prior if x["galaxy"]==label and float(x["case"])==h and float(x["ell"])==0]
            np.testing.assert_allclose([min(gap),max(gap),oq,min(on),max(on)],
                [float(ref[k]) for k in ("qn_min","qn_max","obs_q","obs_n_min","obs_n_max")],atol=1e-11,rtol=0)
        tq = minimum_box(q-obs,v,e)
        tn = [minimum_box(col-obs,v,e) for col in n.T]
        out.append([h,a,b,min(gap),max(gap),oq,min(on),max(on),tq,min(tn),max(tn)])
with open("swap.csv","x") as f:
    writer=csv.writer(f,lineterminator="\n")
    writer.writerow("height speeds errors D_min D_max D_obs_Q D_obs_N_min D_obs_N_max box_Q box_N_min box_N_max".split())
    writer.writerows(out)
