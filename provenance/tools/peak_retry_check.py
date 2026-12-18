"""Require complete accepted transport records and reproduce the baseline gate."""
from pathlib import Path
import json,math,sys

mode=sys.argv[1]
summary=json.loads(Path("summary.json").read_text())
steps=summary["steps"]
assert steps==dict(auto=2,exercise=2,replay=311,half=621,long_gate=2,long_replay=621,long_fine=1242)[mode]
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
    redo=rows[i,0][0]>0 or (mode in ('exercise','long_gate') and i==0)
    assert ((i,1) in rows)==redo and rows[i,int(redo)][0]==0
    if redo:
        retries.append(dict(step=i+1,initial=rows[i,-1],trial=rows[i,0],accepted=rows[i,1]))
assert len(rows)==2*steps+len(retries)
if mode=='long_fine':
    from check_qumond_cosmo_step import records
    import numpy as np
    ends=records(Path("rank_0.log").read_text(),"RAR_QUMOND_EVOLVE_END_V1",5)
    np.testing.assert_array_equal(ends[:,0],np.arange(steps))
    np.testing.assert_allclose(ends[:,3],.02125,rtol=1e-12,atol=0.)
    assert math.isclose(summary["aexp"],.02000715729523397,rel_tol=1e-11)
elif mode=='long_replay':
    assert retries and retries[0]['step']==620
else:
    assert [v['step'] for v in retries]==dict(auto=[],exercise=[1],replay=[311],half=[621],long_gate=[1])[mode]
if mode=='replay':
    assert retries[0]['trial'][0]==1
    assert math.isclose(retries[0]['trial'][1],-5.232944115355672e-14,rel_tol=1e-7)
    assert math.isclose(retries[0]['accepted'][1],8.265493577652343e-15,rel_tol=1e-7)
if mode in ('half','long_replay'):
    stop=620 if mode=='half' else 619
    import re
    import numpy as np
    from check_qumond_cosmo_step import records
    def prefix(path):
        text=Path(path).read_text()
        last=re.search(rf"RAR_QUMOND_EVOLVE_BEGIN_V1\s+{stop}\s",text)
        assert last
        text=text[:last.start()]
        gas=records(text,"RAR_GLOBAL_INVENTORY_V1after_native_birth",33)
        pub=records(text,"RAR_QUMOND_PUBLICATION_V1",10)
        ends=records(text,"RAR_QUMOND_EVOLVE_END_V1",5)
        np.testing.assert_array_equal(ends[:,0],np.arange(stop))
        np.testing.assert_array_equal(gas[:,0],ends[:,0])
        np.testing.assert_allclose(ends[:,3],.0425,rtol=1e-12,atol=0.)
        assert np.isfinite(gas).all() and np.isfinite(pub).all() and (pub[:,9]>0).all()
        return ends[:,:4],gas[:,[1,3,7]],pub[:,[0,1,9]]
    for new,old in zip(prefix("rank_0.log"),prefix("previous.log")):
        np.testing.assert_allclose(new,old,rtol=1e-10,atol=0.)
    assert retries[0]["trial"][0]==1
    assert math.isclose(retries[0]["trial"][1],-2.122e-14 if mode=="half" else -1.265e-14,rel_tol=5e-4 if mode=="long_replay" else 3e-4)
    assert math.isclose(summary["aexp"],.02000715729523397,rel_tol=1e-11)
assert summary['stars']==summary['sinks']==0 and abs(summary['gas_mass_code']-1)<3.e-6
print(json.dumps(dict(mode=mode,rows=len(rows),retries=retries,
    max_imbalance=max(v[2] for v in rows.values()),
    min_accepted=min(rows[i,int((i,1) in rows)][1] for i in range(steps))),indent=2,allow_nan=False))
