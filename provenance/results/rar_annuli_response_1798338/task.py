"""Measure solver dependence in paired histories using only compact gas and flux moments."""
import csv
import json
from pathlib import Path
import numpy as np


def check(a,b):
    np.testing.assert_allclose(a,b,rtol=1.e-10,atol=1.e-15)


def read(d, label, cols):
    lines = (d/label).read_text().splitlines()
    tag = "RAR_FACE_MOMENT_V1" if label=="moments.txt" else "RAR_ANNULUS_V1"
    assert all(line.split()[0]==tag and len(line.split())==cols+1 for line in lines)
    data = np.array([line.split()[1:] for line in lines],float)
    assert np.isfinite(data).all()
    return data


def extract(d):
    cfg = np.loadtxt(d/"rar_windows.in")
    data = read(d,"windows.txt",19)
    flux = read(d,"moments.txt",10)
    assert flux.shape==(48,10)
    state = {}
    for a in data.reshape(-1,6,19):
        key = (int(a[0,0]),int(a[0,1]))
        assert key not in state and np.all(a[:,:2]==key)
        np.testing.assert_array_equal(a[:,2],np.arange(1,7))
        np.testing.assert_array_equal(a[:,5],cfg[12:])
        assert np.all(a[:,6]>0) and np.all(a[:,17]==0)
        state[key] = a
    assert set(state)=={(8,0)}|{(i,k) for i in range(8) for k in (0,1,3)}|{k for k in state if k[1]==2 and 0<=k[0]<8}
    result = []
    for i,f in enumerate(flux.reshape(-1,6,10)):
        start,end,stars = [state[i,k] for k in (0,1,3)]
        remap = state.get((i,2),end)
        check(stars[:,3:],state[i+1,0][:,3:])
        check(f[:,:2],start[:,[0,2]])
        check(f[:,2],end[:,3])
        check(f[:,3],end[:,3]-start[:,3])
        check(end[:,3:5],remap[:,3:5])
        check(end[:,3:5],stars[:,3:5])
        mass = (start[:,6]+end[:,6])*.5
        scale = mass*f[:,3]
        # The estimate uses mass and momentum columns and the hydrodynamic fluxes.
        estimate = (f[:,4]-end[:,11]+f[:,6:].sum(axis=1))/scale
        direct = (f[:,5]+end[:,12])/(2*mass)
        moving = (start[:,12]+end[:,12])/(2*mass)
        thermal = (start[:,13]+end[:,13])/(2*mass)
        steady = (start[:,[10,13,14,15]]+end[:,[10,13,14,15]]).sum(axis=1)/(2*mass)
        change = (start[:,11]-end[:,11])/scale
        mesh = (remap[:,11]-end[:,11])/scale
        sources = (stars[:,11]-remap[:,11])/scale
        result.append(dict(direct=direct,estimated=estimate,error=estimate-direct,thermal=thermal,
                           moving=moving,steady=steady,time=change,continuum=steady+change-moving,
                           remap=mesh,sources=sources,leaves=end[:,18],mass=mass,a=end[:,4]))
    return {k:np.array([step[k] for step in result]) for k in result[0]},state[0,0]


def rms(a):
    return float(np.sqrt(np.mean(a*a)))


def stats(x):
    return dict(rms_direct=rms(x["direct"]),rms_moving=rms(x["moving"]),
                relative_balance=rms(x["error"])/rms(x["direct"]),
                relative_continuum=rms(x["continuum"])/rms(x["moving"]),
                relative_full_update=rms(x["continuum"]-x["remap"]-x["sources"])/rms(x["moving"]),
                rms_steady=rms(x["steady"]),rms_time=rms(x["time"]),
                rms_sources=rms(x["sources"]),rms_remap=rms(x["remap"]),
                nonpositive=int((x["direct"]<=0).sum()))


def minus(a,b):
    return {k:v-b[k] for k,v in a.items()}


all_terms = {}
report = {}
for model in ("newton","qumond"):
    left,right = (Path(s)/model for s in ("llf","hllc"))
    a,b = [(p/"effective.nml").read_text() for p in (left,right)]
    assert "riemann='llf'" in a and a.replace("riemann='llf'","riemann='hllc'")==b
    np.testing.assert_array_equal(np.loadtxt(left/"rar_windows.in"),np.loadtxt(right/"rar_windows.in"))
    l,init_l = extract(left)
    h,init_h = extract(right)
    np.testing.assert_array_equal(init_l,init_h)
    check(l["a"],h["a"])
    all_terms["llf",model] = l
    all_terms["hllc",model] = h
for solver in ("llf","hllc"):
    q,n = [all_terms[solver,k] for k in ("qumond","newton")]
    check(q["a"],n["a"])
    all_terms[solver,"difference"] = minus(q,n)
    report[solver] = {k:stats(v) for (s,k),v in all_terms.items() if s==solver}
report["change"] = {}
for model in ("newton","qumond","difference"):
    l,h = [all_terms[s,model] for s in ("llf","hllc")]
    v = minus(h,l)
    r = v["direct"]
    report["change"][model] = dict(
        relative_force=rms(r)/rms(l["direct"]),
        relative_moving=rms(v["moving"])/rms(l["moving"]),
        relative_to_llf_gap=rms(r)/rms(all_terms["llf","difference"]["direct"]),
        shifted_signs=int(np.sum(l["direct"]*h["direct"]<0)),
        changed_counts=int(np.sum(l["leaves"]!=h["leaves"])),
        relative_by_step=[rms(y)/rms(x) for x,y in zip(l["direct"],r,strict=True)])
with open("solver.csv","x",newline="") as out:
    w = csv.writer(out,lineterminator="\n")
    w.writerow(["solver","model","step","ring",*l])
    for (solver,model),vals in all_terms.items():
        for i,j in np.ndindex((8,6)):
            w.writerow([solver,model,i,j+1,*(v[i,j] for v in vals.values())])
Path("response.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
assert max(stats(v)["relative_balance"] for v in all_terms.values())<1.e-8
print("SOLVER_RESPONSE_VERIFIED")
