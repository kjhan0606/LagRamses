"""Audit per-star progress and global post-exchange inventories, on four MPI ranks."""
from pathlib import Path
import json
import math
import re
import struct

import h5py
import numpy as np

lookup_min=None
birth_z={}
resumed_z={}


def abundance(mode,i):
    return (resumed_z if mode=="resume" else birth_z)[i] if lookup_min else 0.


def records(log, name, n):
    def number(x):
        return float(re.sub(r"^([-+0-9.]+)([-+]\d{3})$", r"\1E\2", x.replace("D","E")))
    data = [[number(v) for v in line.split(None,n)[:n]] for line in log.split(name)[1:]]
    assert all(len(row)==n and all(map(math.isfinite,row)) for row in data), name
    return data


def bitpattern(value):
    return struct.pack(">d",value).hex().upper()


def stars(mode, num):
    with h5py.File(f"{mode}/output_{num:05}/data_{num:05}.h5") as f:
        p=f["particles"]
        valid=p["identity"][:]>0
        ids=p["identity"][:][valid]
        assert len(ids)==len(set(ids))
        for i,z in zip(ids,p["metallicity"][:][valid]):
            assert bitpattern(z)==bitpattern(abundance(mode,int(i)))
        return {int(i): (bitpattern(age),m0,m) for i,age,m0,m in
                zip(ids,p["indtab"][:][valid],p["mp0"][:][valid],p["mass"][:][valid])}


def transactions(mode, start, end):
    updates={}
    born={}
    for rank in range(1,5):
        log=Path(f"{mode}/rank_{rank-1}.log").read_text()
        for b in records(log,"RAR_STELLAR_BIRTH_V1",13):
            identity=int(b[3])
            assert identity not in born and b[1]==7 and start<=b[0]<end
            born[identity]=(int(b[0]),b[6])
        tagged=[line.splitlines()[0].split() for line in log.split("RAR_POPIII_ID_V1")[1:]]
        p=records(log,"RAR_POPIII_V1",12)
        assert len(tagged)==len(p)
        if lookup_min:
            tagged_all=[line.splitlines()[0].split() for line in log.split("RAR_MPI_SSP_ID_V1")[1:]]
        else:
            tagged_all=tagged
        c=records(log,"RAR_STELLAR_COMMIT_V1",29)
        e=records(log,"RAR_STELLAR_ELEMENT_V1",9)
        assert len(tagged_all)==len(c) and len(e)==11*len(c)
        count=0
        for j,(marker,gas) in enumerate(zip(tagged_all,c)):
            assert len(marker)==(12 if lookup_min else 10)
            task,lev,slot,cell,identity,step,owner,tick=map(int,marker[:8])
            assert task==rank and 1<=owner<=4 and identity>0 and start<=step<end
            assert gas[:4]==[rank,lev,slot,cell]
            z=abundance(mode,identity)
            if lookup_min:
                assert marker[10:]==[bitpattern(z),bitpattern(max(z,lookup_min) if z else 0.)]
            key=(identity,step)
            assert key not in updates
            assert math.isclose(struct.unpack(">d",bytes.fromhex(marker[9]))[0],
                                gas[4],rel_tol=1.e-13)
            assert math.isclose(gas[6],gas[10],abs_tol=1e-18,rel_tol=1e-8)
            assert gas[10]>=0 and gas[15]>=0
            s=None
            if z==0:
                assert tagged[count]==marker[:10]
                s=p[count]
                count+=1
                assert s[:5]==gas[:5]
                assert min(s[7:])>=0 and 0<=s[5]<s[6] and (s[8]>0)==(s[9]>0)
                assert math.isclose(s[8]/gas[7],gas[10],abs_tol=1e-18,rel_tol=1e-8)
                if s[8]:
                    assert gas[10]>0
                    heat=(gas[14]-math.fsum(x*x for x in gas[11:14])/(2*gas[10]))*gas[9]
                    assert math.isclose(heat,s[9],rel_tol=1e-7)
                else:
                    assert gas[10:15]==[0.]*5
            for k,row in enumerate(e[11*j:11*j+11]):
                assert row[:5]==gas[:5] and row[5:7]==[k+1,k+7]
                assert min(row[7:])>=0
                # Record the same relative test explicitly for the enriched
                # events. H and He changes can be near a cell mass ULP.
                if not z:
                    assert math.isclose(row[7],row[8],rel_tol=1e-8)
                assert math.isclose(row[8],gas[16+k],rel_tol=1e-12,abs_tol=1.e-25)
            requested=[row[7] for row in e[11*j:11*j+11]] if z else None
            updates[key]=(marker[8],marker[9],tick,rank,owner,s,gas,requested)
        assert count==len(p)
    return updates,born


def budget(mode,start,end,updates):
    log=Path(f"{mode}/rank_0.log").read_text()
    def inventory(stage):
        rows=np.array(records(log,"RAR_GLOBAL_INVENTORY_V1"+stage,34))
        np.testing.assert_array_equal(rows[:,0],np.arange(start,end))
        assert not rows[:,27:].any() and not rows[:,23:25].any()
        return rows
    before=inventory("before_native_return")
    after=inventory("after_native_return")
    final=inventory("after_native_birth")
    drift=np.max(abs(final[:,3]+final[:,26]-before[0,3]-before[0,26]))
    assert drift<2.e-11
    predicted=np.zeros((end-start,19))
    for (_,step),row in updates.items():
        predicted[step-start]+=row[6][10:]
    actual=after[:,3:22]-before[:,3:22]
    # Global subtraction of two nearly equal, volume-weighted totals.
    scale=np.maximum(abs(after[:,3:22]),abs(before[:,3:22]))
    limit=2.e-12*scale+1.e-8*abs(predicted)+1.e-21
    ratios=abs(actual-predicted)/limit
    failures=[dict(step=int(j+start),field=int(k+1),before=before[j,k+3],after=after[j,k+3],
                   measured=actual[j,k],predicted=predicted[j,k],limit=limit[j,k],ratio=ratios[j,k])
              for j,k in zip(*np.where(ratios>1))]
    if not lookup_min:
        assert not failures,failures
    np.testing.assert_allclose(before[:,26]-after[:,26],predicted[:,0],rtol=1.e-8,atol=1.e-17)
    assert np.sum(predicted[:,4])>0
    return dict(max_drift=drift,max_gas_discrepancy=np.max(abs(actual-predicted),axis=0).tolist(),
                inventory_failures=failures,inventory_pass=not failures,
                total_energy_deposited_code=predicted[:,4].sum(),
                total_energy_measured_code=actual[:,4].sum())


def chain(updates,born,initial,final,start,end):
    assert not (born.keys() & initial.keys()) and set(final)==born.keys()|initial.keys()
    expected=0
    for i,(last,m0,m) in final.items():
        if i in initial:
            current,mass0,mass=initial[i]
            assert mass0==m0
            first=start
        else:
            step,mass=born[i]
            assert math.isclose(mass,m0,rel_tol=1.e-14)
            current=bitpattern(0.)
            first=step+1
        for step in range(first,end):
            entry=updates[i,step]
            assert entry[0]==current and int(entry[1],16)>int(current,16)
            current=entry[1]
            mass-=entry[6][6]
            expected+=1
        assert current==last and math.isclose(mass,m,rel_tol=1.e-12)
    assert len(updates)==expected


def summary(updates):
    updates={k:r for k,r in updates.items() if r[5] is not None}
    returns=[(i,r) for (i,step),r in updates.items() if r[5][8]>0]
    return dict(intervals=len(updates),positive=len(returns),distinct=len(set(i for i,r in returns)),
                ranks=sorted(set(r[3] for i,r in returns)),remote=sum(r[3]!=r[4] for i,r in returns),
                total_mass_msun=math.fsum(r[5][8] for i,r in returns),
                injected_energy_erg=math.fsum(r[5][9] for i,r in returns))


def compositions(mode):
    values={}
    for rank in range(4):
        log=Path(f"{mode}/rank_{rank}.log").read_text()
        for row in records(log,"RAR_BIRTH_COMPOSITION_V1",17):
            i=int(row[3])
            assert i not in values and row[4]>=0 and bitpattern(row[4])==bitpattern(row[5])
            values[i]=row[4]
    return values


def enriched(rows,mode="continuous"):
    events=[]
    for (i,step),entry in sorted(rows.items()):
        if entry[5] is not None:
            continue
        g=entry[6]
        z=abundance(mode,i)
        mass=g[10]*g[7]
        ratios=[abs(a-b)/max(a,b) if a or b else 0.
                for a,b in zip(entry[7],g[16:27])]
        events.append(dict(id=i,step=step,rank=entry[3],owner=entry[4],
                           z=z,lookup=max(z,lookup_min),mass_msun=mass,
                           max_element_relative=max(ratios),
                           element_failures=[j+1 for j,r in enumerate(ratios) if r>1.e-8],
                           max_element_error_code=max(abs(a-b) for a,b in zip(entry[7],g[16:27])),
                           tracked_heavy_msun=math.fsum(entry[7][2:])*g[7],
                           metals_msun=g[15]*g[7],above_passive_msun=g[15]*g[7]-z*mass,
                           passive_shift_msun=max(lookup_min-z,0.)*mass))
    return events


fields=Path("fields.json")
if fields.exists():
    lookup_min=json.loads(fields.read_text()).get("lookup_min")
split=197 if lookup_min else 192
if lookup_min:
    birth_z=compositions("continuous")
    assert 0<birth_z[94]<lookup_min
whole,births=transactions("continuous",0,200)
if lookup_min:
    # Only the pre-existing particles come from the file. Later births
    # must match their own branch's gas exactly, including the low bits.
    resumed_z={i:birth_z[i] for i,b in births.items() if b[0]<split}
    resumed_births=compositions("resume")
    assert not (resumed_z.keys() & resumed_births.keys())
    resumed_z.update(resumed_births)
repeat,new_births=transactions("resume",split,200)
if lookup_min:
    assert births.keys()==birth_z.keys() and births[94][0]==193
    assert resumed_births.keys()==new_births.keys()
    for i,z in resumed_births.items():
        assert math.isclose(z,birth_z[i],rel_tol=1.e-10,abs_tol=0)
mid=stars("continuous",1)
past={k:r for k,r in whole.items() if k[1]<split}
future={k:r for k,r in whole.items() if k[1]>=split}
chain(past,{i:b for i,b in births.items() if b[0]<split},{},mid,0,split)
late={i:b for i,b in births.items() if b[0]>=split}
assert new_births==late
chain(future,late,mid,stars("continuous",2),split,200)
chain(repeat,new_births,mid,stars("resume",2),split,200)
assert future.keys()==repeat.keys()
worst=0.
for key,r in future.items():
    new=repeat[key]
    assert r[:3]==new[:3]
    np.testing.assert_allclose(r[6][15:27],new[6][15:27],rtol=1e-10,atol=1e-23)
    if r[5] is None:
        assert new[5] is None
        np.testing.assert_allclose(r[7],new[7],rtol=1.e-13,atol=0)
        np.testing.assert_allclose(r[6][10:15],new[6][10:15],rtol=1e-10,atol=1e-23)
        continue
    np.testing.assert_allclose(r[5][5:],new[5][5:],rtol=1e-13,atol=0)
    for a,b in zip(r[5][8:10],new[5][8:10]):
        if a!=0:
            worst=max(worst,abs(a-b)/abs(a))
active=lambda rows: {i for (i,step),v in rows.items() if v[5] is not None and v[5][8]>0}
continuing=active(past)&active(repeat)
onsets=(active(repeat)-active(past))&mid.keys()
assert continuing and (lookup_min or onsets)
result=dict(before=summary(past),after=summary(future),resumed=summary(repeat),
            continuous_budget=budget("continuous",0,200,whole),
            restart_budget=budget("resume",split,200,repeat),
            stars_at_restart=len(mid),continued_ids=sorted(continuing),onset_ids=sorted(onsets),
            new_stars=len(new_births),largest_source_relative_difference=worst)
if lookup_min:
    assert (94,split-1) in past and (94,split) in repeat
    result.update(lookup_min=lookup_min,primordial_counts_only=True,
                  new_birth_z={i:[birth_z[i],resumed_z[i]] for i in new_births},
                  enriched_continuous=enriched(whole),enriched_resumed=enriched(repeat,"resume"))
    result["enriched_element_relative_pass"]=all(
        not event["element_failures"] for event in enriched(whole)+enriched(repeat,"resume"))
result["conservation_pass"]=bool(result.get("enriched_element_relative_pass",True) and
    result["continuous_budget"]["inventory_pass"] and result["restart_budget"]["inventory_pass"])
print(json.dumps(result,indent=2,allow_nan=False))
