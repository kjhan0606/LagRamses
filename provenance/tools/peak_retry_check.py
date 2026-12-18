"""Require complete accepted transport records and reproduce the baseline gate."""
from pathlib import Path
import json,math,sys

mode=sys.argv[1]
summary=json.loads(Path("summary.json").read_text())
steps=summary["steps"]
assert steps==(311 if mode=='replay' else 2)
if mode=='auto':
    prior=json.loads(Path(sys.argv[2]).read_text())
    assert prior.keys()==summary.keys()
    for k,v in prior.items():
        if isinstance(v,float):
            assert math.isclose(summary[k],v,rel_tol=1.e-10,abs_tol=1.e-16 if "residual" in k else 0),k
        else:
            assert summary[k]==v,k
rows={}
for line in Path("rank_0.log").open():
    if not line.startswith("RAR_TRANSPORT_RETRY_V1"):continue
    tag,i,j,n,bad,low,err=line.split()
    key=int(i),int(j)
    assert key not in rows and int(n)==256**3
    assert math.isfinite(float(low)) and 0<=float(err)<=1e-11
    assert (int(bad)>0)==(float(low)<=0)
    rows[key]=(int(bad),float(low),float(err))
retries=[]
for i in range(steps):
    assert rows[i,-1][0]==0
    redo=rows[i,0][0]>0 or (mode=='exercise' and i==0)
    assert ((i,1) in rows)==redo and rows[i,int(redo)][0]==0
    if redo:
        retries.append(dict(step=i+1,initial=rows[i,-1],trial=rows[i,0],accepted=rows[i,1]))
assert len(rows)==2*steps+len(retries)
assert [v['step'] for v in retries]==dict(auto=[],exercise=[1],replay=[311])[mode]
if mode=='replay':
    assert retries[0]['trial'][0]==1
    assert math.isclose(retries[0]['trial'][1],-5.232944115355672e-14,rel_tol=1e-7)
    assert math.isclose(retries[0]['accepted'][1],8.265493577652343e-15,rel_tol=1e-7)
assert summary['stars']==summary['sinks']==0 and abs(summary['gas_mass_code']-1)<3.e-6
print(json.dumps(dict(mode=mode,rows=len(rows),retries=retries,
    max_imbalance=max(v[2] for v in rows.values()),
    min_accepted=min(rows[i,int((i,1) in rows)][1] for i in range(steps))),indent=2,allow_nan=False))
