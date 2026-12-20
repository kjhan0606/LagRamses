"""Test an eight-rank restart against the same trajectory with uninterrupted AGN and stellar feedback."""
import json
from pathlib import Path
import re
import struct
import sys

import h5py
import numpy as np
from peak_l_p3_audit import MASS, records, stellar


def bits(x):
    return struct.pack(">d", x).hex().upper()


def snapshot(path):
    with h5py.File(path) as f:
        p = f["particles"]
        idx = p["ptypep"][:] == 1
        ids = p["identity"][:][idx]
        assert len(ids) == len(set(ids)) and (ids > 0).all()
        assert (p["mass"][:][idx] <= p["mp0"][:][idx]).all()
        progress = {int(i):bits(x) for i,x in zip(ids,p["indtab"][:][idx])}
        return int(np.asarray(f["header"].attrs["nstep_coarse"]).item()), progress


def read(root, mode):
    logs = [(root/mode/f"rank_{i}.log").read_text() for i in range(8)]
    audit = stellar(logs)
    events = {}
    birth = {}
    for rank, log in enumerate(logs,1):
        for b in records(log,"RAR_STELLAR_BIRTH_V1",13):
            assert b[3] not in birth
            birth[int(b[3])] = [rank,*b[:2],*b[4:]]
        tags = [line.splitlines()[0].split() for line in log.split("RAR_POPIII_ID_V1")[1:]]
        p = records(log,"RAR_POPIII_V1",12)
        commits = {tuple(x[:5]):x for x in records(log,"RAR_STELLAR_COMMIT_V1",28)}
        assert len(p) == len(tags)
        for tag, row in zip(tags,p):
            task,lev,slot,cell,i,step,owner,tick = map(int,tag[:8])
            assert task == rank and 1 <= owner <= 8 and len(tag)==10
            assert list(row[:4]) == [rank,lev,slot,cell]
            gas = commits[tuple(row[:5])]
            key = step,i
            assert key not in events
            events[key] = (tag[8],tag[9],rank,owner,tick,*row[4:],*gas[10:])
    text = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", logs[0])
    pre,post = [records(text,"RAR_GLOBAL_INVENTORY_V1"+k+"_agn",33) for k in ("before","after")]
    np.testing.assert_array_equal(np.delete(pre,7,axis=1),np.delete(post,7,axis=1))
    assert (pre[:,32]==1).all()
    heat = (post[:,7]-pre[:,7])*MASS*(16*1.e5*float(np.float32(67.36))/pre[:,1])**2
    return audit,events,birth,pre,heat

root = Path(sys.argv[1])
assert not sys.flags.optimize
start, saved = snapshot(root/"continuous/output_00001/data_00001.h5")
end, last = snapshot(root/"continuous/output_00002/data_00002.h5")
stop, resumed = snapshot(root/"resume/output_00002/data_00002.h5")
assert (start,end)==(2,4)
a,ref,new,pre,h = read(root,"continuous")
b,rep,new2,post,h2 = read(root,"resume")
assert len(saved)==75
np.testing.assert_array_equal(pre[:,0],np.arange(5))
np.testing.assert_array_equal(post[:,0],np.arange(start,5))
ref = {k:v for k,v in ref.items() if k[0]>=start}
new = {k:v for k,v in new.items() if v[1]>=start}
def gaps(events):
    prev = dict(saved)
    lost = []
    for (k,i),row in sorted(events.items()):
        if prev.get(i,bits(0.))!=row[0]:
            lost.append([k,i])
        prev[i]=row[1]
    return lost
common = sorted(set(ref)&set(rep))
def error(x,y):
    a1,a2 = np.asarray(x),np.asarray(y)
    return float(np.max(abs(a1-a2)/np.maximum(1e-300,np.maximum(abs(a1),abs(a2))),initial=0.))
def body(d):
    return [d[k][5:] for k in common]
def event_totals(d):
    return dict(positive=sum(bool(v[9]>0) for v in d.values()),nonlocal_positive=sum(bool(v[9]>0 and v[2]!=v[3]) for v in d.values()),
                ejecta_msun=sum(v[9] for v in d.values()),heat_erg=sum(v[10] for v in d.values()))
report = dict(start=start,end=end,stop=stop,saved_stars=len(saved),final_counts=[len(last),len(resumed)],
    same_progress=last==resumed,continuous_gaps=gaps(ref),restart_gaps=gaps(rep),
    matched_updates=len(common),different_update_keys=len(set(ref)^set(rep)),
    different_ages=sum(ref[k][:2]!=rep[k][:2] for k in common),
    different_owners_or_ticks=sum(ref[k][2:5]!=rep[k][2:5] for k in common),
    source_relative_max=error(body(ref),body(rep)),same_birth_ids=set(new)==set(new2),
    birth_counts=[len(new),len(new2)],birth_error=error([new[k] for k in sorted(set(new)&set(new2))],
        [new2[k] for k in sorted(set(new)&set(new2))]),
    reference=event_totals(ref),restart=event_totals(rep),stellar=[a,b],
    aexp=[pre[start:,1].tolist(),post[:,1].tolist()],black_hole_mass=[pre[start:,28].tolist(),post[:,28].tolist()],
    heat_erg=[h[start:].tolist(),h2.tolist()],heat_relative=error(h[start:],h2),
    inventory_column_differences={str(i):[pre[start:,i].tolist(),post[:,i].tolist()] for i in range(33)
                                  if not np.array_equal(pre[start:,i],post[:,i])},
    duplicate_visits=[pre[start:,29].tolist(),post[:,29].tolist()],
    inventory_max_absolute_excluding_duplicate_visits=float(np.delete(abs(pre[start:]-post),29,axis=1).max()))
def clouds():
    from scipy.spatial import cKDTree
    data = []
    for mode in ("continuous","resume"):
        with h5py.File(root/mode/"output_00002/data_00002.h5") as f:
            p = f["particles"]
            mask = p["ptypep"][:]==2
            names = ("identity","levelp","mass","x_1","x_2","x_3","v_1","v_2","v_3")
            data.append(np.column_stack([p[k][:][mask] for k in names]))
    x,y = data
    assert x.shape==y.shape and len(x)>1
    distance,index = cKDTree(y[:,3:6]%1,boxsize=1).query(x[:,3:6]%1,k=2)
    if len(set(index[:,0]))!=len(x) or (distance[:,0]>=distance[:,1]).any():
        return dict(n=len(x),unique_match=False)
    y = y[index[:,0]]
    return dict(n=len(x),unique_match=True,ids_equal=bool(np.array_equal(x[:,0],y[:,0])),
                levels_equal=bool(np.array_equal(x[:,1],y[:,1])),
                max_mass_abs=float(abs(x[:,2]-y[:,2]).max()),mass_error_relative=error(x[:,2],y[:,2]),
                max_periodic_separation=float(distance[:,0].max()),nearest_alternative=float(distance[:,1].min()),
                velocity_max_abs=float(abs(x[:,6:]-y[:,6:]).max()))
report["clouds"] = clouds()
print(json.dumps(report,allow_nan=False,indent=2))
