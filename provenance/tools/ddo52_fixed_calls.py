"""Keep the original DDO 52 mock estimates fixed while varying prediction centres."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def read(name):
    return json.loads(Path(name).read_bytes())


def rows(name):
    with open(name) as f:
        return list(csv.DictReader(f))


score = read("full_ring.json")
pairs = read("manifest.json")["test"]
assert [s for s, _ in pairs] == read("plan.json")["test"]
digests = {s:d for part,s,d in score["inputs"] if part=="test"}
assert len(digests)==len(pairs)==36
labels = ["qumond","nfw_plus_baryons"]
truth = np.array([score["force_dex"][m] for m in labels])
bounds = np.array([score["intervals"][m]["bounds_dex"] for m in labels])
np.testing.assert_allclose(bounds.mean(axis=1),truth,rtol=0,atol=1e-13)
half = np.diff(bounds,axis=1).ravel()/2
mock = []
noise = set()
for seed,path in pairs:
    raw=(Path(path)/"recovery.json").read_bytes()
    assert hashlib.sha256(raw).hexdigest()==digests[seed]
    report=json.loads(raw)
    assert report["common"]["seed"]==seed
    noise.add(report["common"]["noise_sha256"])
    mock.append([report["models"][m]["estimated_pressure_dex"] for m in labels])
    np.testing.assert_allclose([report["models"][m]["force_dex"] for m in labels],truth,rtol=0,atol=1e-11)
mock=np.array(mock)
assert len(noise)==36 and np.isfinite(mock).all()


def decisions(grid):
    # Bits 1 and 2 indicate compatibility with QUMOND and NFW respectively.
    delta=abs(mock[None,:,:,None]-np.asarray(grid)[:,None,None,:])
    return (delta<=half).astype(int) @ np.array([1,2])


base=decisions([truth])[0]
assert [np.bincount(base[:,k],minlength=4).tolist() for k in range(2)]==[[0,19,0,17],[2,0,14,20]]
cases={}
for row in rows("counts.csv"):
    if row["scope"]!="fine_known":
        continue
    key=(int(row["mesh"]),row["map"],float(row["stellar"]),float(row["concentration"]))
    key+=("block"+row["R"]+"x"+row["Z"],)
    assert key not in cases
    cases[key]=[float(row["Q_dex"]),float(row["N_dex"])]
assert len(cases)==144
for mesh in (256,512):
    for row in rows(f"gaps{mesh}.csv"):
        if row["family"]!="nfw" or row["sampler"]!="centres":
            continue
        key=mesh,row["map"],float(row["stellar"]),float(row["concentration"])
        centre=[float(row["qumond"]),float(row["halo"])]
        if float(row["edge_kpc"])==6:
            np.testing.assert_allclose(centre,cases[key+("block6x1",)],rtol=0,atol=1e-11)
        else:
            key+=(row["axis"]+row["edge_kpc"],)
            assert key not in cases
            cases[key]=centre
assert len(cases)==288
summary={}
with open("calls.tsv","x") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["scope","injection","seed","original","possible","any_candidate"])
    for scope in ("padding125","edges125","padding250","edges250","padding_both","edges_both","maps_halo125","maps_halo_both"):
        grid=[]
        for (mesh,gas,s,c,block),centre in cases.items():
            if scope.endswith("125") and mesh!=512 or scope.endswith("250") and mesh!=256:
                continue
            if not scope.startswith("maps") and (gas,s,c)!=("natural",0.,0.):
                continue
            if not scope.startswith("edges") and not block.startswith("block"):
                continue
            grid.append(centre)
        calls=decisions(grid)
        assert len(grid)==(8 if scope.startswith("edges") else 4)*(2 if scope.endswith("both") else 1)*(18 if scope.startswith("maps") else 1)
        summary[scope]={"settings":len(grid)}
        for i,m in enumerate(labels):
            own=1+i
            x=calls[:,:,i]
            accepted=np.bitwise_or.reduce(x,axis=0)
            stable=(x==x[0]).all(axis=0)
            unique=(x==own).all(axis=0)
            summary[scope][m]=dict(variable=int((~stable).sum()),always_correct=int(unique.sum()),
                original_correct_lost=int(((base[:,i]==own)&~unique).sum()),
                always_both=int((x==3).all(axis=0).sum()),ever_wrong_only=int((x==3-own).any(axis=0).sum()),
                union_counts=np.bincount(accepted,minlength=4).tolist())
            for j,(seed,_) in enumerate(pairs):
                w.writerow([scope,m,seed,base[j,i],",".join(map(str,np.unique(x[:,j]))),accepted[j]])
Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
