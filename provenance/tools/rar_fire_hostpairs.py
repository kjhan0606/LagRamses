"""Find matched outer annuli without using the ordering of the gravity predictions."""
import csv
import sys
from itertools import combinations

import numpy as np
sys.path.insert(0,".")
from native import frame, write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def rank(t):
    return (-int(t["stable"]),t["limit"],t["a"]-t["b"],t["a"])


def radii(old,short):
    return np.arange(6,83 if short else 119,4 if old else 1)


hosts = ("m11b","m11c","m11d","m11e","m11h","m11i","m11q","m11v")
archive = {(t["host"],float(t["r"])):t for t in read("radii")}
prior = {(t["halo"],float(t["a"]),float(t["b"])):float(t["limit"]) for t in read("candidates")}
for h in ("m11c","m11q","m11v"):
    for t in read("pairs_"+h):
        prior[h,float(t["a"]),float(t["b"])] = max(abs(float(t[k])) for k in ("fine","middle","wide"))
fields = {}
for tag in ("core","m11c","m11q","m11v"):
    for t in read(tag):
        key = t.get("halo",tag),int(t["n"]),float(t.get("radius",t.get("R")))
        assert key not in fields
        fields[key] = [float(t[k]) for k in ("bar","total","Q")]
assert len(fields)==8*3*160
counts,windows,candidates,probes = [],[],[],[]
for h in hosts:
    with np.load(h+".npz",allow_pickle=False) as data:
        gas = data["gas"]
    normal = frame(gas,10.)
    z = gas[:,:3]@normal
    R = np.linalg.norm(gas[:,:3]-z[:,None]*normal,axis=1)
    select = (abs(z)<1.)&(gas[:,7]>0)
    R,w = R[select],(gas[:,3]*gas[:,7])[select]
    eligible,g = {},{}
    for i in radii(False,False):
        r = i/8.
        weight = w[(R>=r-.25)&(R<r+.25)]
        neff = weight.sum()**2/(weight@weight) if len(weight) else 0.
        g[i] = np.array([fields[h,n,r] for n in (512,256,384)])
        high,mid,wide = g[i]
        error = max(abs(mid/high-1).max(),abs(wide/mid-1).max()) if g[i].min()>0 else np.inf
        eligible[i] = bool(neff>=100. and error<.05)
        windows.append(dict(host=h,r=r,neff=neff,error=error,eligible=int(eligible[i])))
        if (h,r) in archive:
            t = archive[h,r]
            np.testing.assert_allclose(neff,float(t["neff"]),rtol=1.e-9,atol=1.e-9)
            np.testing.assert_allclose(high,[float(t[k]) for k in ("bar","total","Q")],rtol=1.e-8,atol=1.e-24)
            assert eligible[i]==bool(int(t["eligible"]))
    def mismatch(i,j):
        if i<=56 or not eligible.get(i) or not eligible.get(j):
            return np.inf
        return max(abs(np.log10(g[j][:,0]/g[i][:,0])))
    old = {}
    for i,j in combinations(radii(True,True),2):
        if j-i>=16 and eligible[i] and eligible[j]:
            old[h,i/8.,j/8.] = max(abs(np.log10(g[j][:,0]/g[i][:,0])))
    assert set(old)=={key for key in prior if key[0]==h}
    np.testing.assert_allclose(list(old.values()),[prior[key] for key in old],atol=1.e-10)
    for coarse,short in ((True,True),(False,True),(True,False),(False,False)):
        group = dict(host=h,step=.5 if coarse else .125,last=10.25 if short else 14.75)
        outer = [i for i in radii(coarse,short) if i>56]
        test = []
        for i,j in combinations(outer,2):
            if j-i<16 or not (eligible[i] and eligible[j]):
                continue
            delta = np.log10(g[j][:,0]/g[i][:,0])
            limit = mismatch(i,j)
            stable = i-2>56 and j+2<=outer[-1] and max(mismatch(i-2,j-2),mismatch(i+2,j+2))<=.03
            test.append(dict(**group,a=i/8.,b=j/8.,limit=limit,stable=int(stable),
                             bar=delta[0],bar_mid=delta[1],bar_wide=delta[2]))
        matched = [t for t in test if t["limit"]<=.03]
        best = min(matched,key=rank) if matched else None
        closest = min(test,key=lambda t:t["limit"]) if test else None
        rejected = [t for t in test if t["limit"]>.03]
        miss = min(rejected,key=lambda t:t["limit"]) if rejected else {}
        counts.append(dict(**group,rings=sum(eligible[i] for i in outer),examined=len(test),
            matches=len(matched),stable=sum(t["stable"] for t in matched),
            best_a=best["a"] if best else "",best_b=best["b"] if best else "",
            closest=closest["limit"] if closest else "",miss_a=miss.get("a",""),miss_b=miss.get("b",""),
            miss_limit=miss.get("limit","")))
        for t in matched:
            t["chosen"] = int(t is best)
            candidates.append(t)
        if not (coarse or short):
            probes.extend(test)
    print(h,len(old),counts[-1]["matches"],counts[-1]["stable"],flush=True)
assert len(archive)==160 and len(counts)==32
write("windows",windows)
write("choices",candidates)
write("census",counts)
write("scan",probes)
# The pair selection is complete. Score every match before projecting velocities.
scores = []
for t in candidates:
    delta = np.log10(np.array([np.array(fields[t["host"],n,t["b"]])/fields[t["host"],n,t["a"]]
                              for n in (512,256,384)]))
    np.testing.assert_allclose(delta[:,0],[t[k] for k in ("bar","bar_mid","bar_wide")],atol=1.e-12)
    scores.append(dict(**t,total=delta[0,1],Q=delta[0,2],total_min=min(delta[:,1]),
                  total_max=max(delta[:,1]),Q_min=min(delta[:,2]),Q_max=max(delta[:,2]),
                  reversal=int(max(delta[:,1])<0<min(delta[:,2]))))
write("intrinsic",scores)
print("HOST_PAIRS_VERIFIED")
