"""Audit each stellar kick and cross-rank transfer in the coarsening fixture."""
from pathlib import Path
import json,re,os
boost=float(os.getenv('TEST_BOOST','4'))
import numpy as np

root=Path("run")
log=(root/"rank_0.log").read_text()
def rows(label,n):
    a=np.array([[float(x) for x in t.split(None,n)[:n]] for t in log.split(label)[1:]])
    assert len(a) and a.shape[1]==n and np.isfinite(a).all()
    return a
def state(tag,i,n):
    result={}
    for rank in range(1,5):
        file=root/f"{tag}_{i:05d}_rank{rank:05d}.tsv"
        for line in file.read_text().splitlines():
            if not line.strip() or line.startswith("#"):continue
            fields=line.split()
            key=int(fields[1])
            x=np.array(fields,dtype=float)
            assert key>0 and key not in result and len(x)==n and np.isfinite(x).all() and x[3]>0
            result[key]=(rank,x)
    return result
pub=rows("RAR_QUMOND_PUBLICATION_V1",10)
inv=rows("RAR_GLOBAL_INVENTORY_V1after_native_birth",34)
remap=rows("RAR_QUMOND_REGRID_INVENTORY_V1",21)
mesh=rows("RAR_QUMOND_MPI_REGRID_V1",4)
steps=50
assert len(pub)==2*steps+1+len(remap) and len(inv)==steps
assert np.array_equal(inv[:,0],np.arange(steps))
assert np.max(abs(pub[:,5:7]))<=1e-9 and np.max(abs(pub[:,7]))<=1e-12
assert np.max(abs(remap[:,2:]))<=1e-11
assert np.any(mesh[:,2]>mesh[:,3])
counts=np.zeros(steps,dtype=int)
for path in root.glob("rank_*.log"):
    for step,lev,rank,num in re.findall(r"CLOUD_PARENT_COUNT\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)",path.read_text()):
        counts[int(step)]+=int(num)
assert counts[5:].max()>0
idx=0
prior=state("particles_epoch",0,13)
moved=set()
wrapped=set()
transfers=0
maxmove=0.
def close(a,b):
    np.testing.assert_allclose(a,b,atol=2e-14,rtol=1e-13)
for step in range(steps):
    motion=state("particle_step",step,26)
    before=state("particles_epoch",idx+1,13)
    assert prior.keys()==motion.keys()==before.keys()
    idx+=2
    if step in remap[:,0]:
        middle=state("particles_epoch",idx,13)
        assert middle.keys()==before.keys()
        for key,(rank,x) in middle.items():
            assert rank==before[key][0]
            close(x[:7],before[key][1][:7])
        idx+=1
    after=state("particles_epoch",idx,13)
    assert prior.keys()<=after.keys()
    close([len(after),sum(x[3] for r,x in after.values())],inv[step,25:27])
    for key,(rank,x) in motion.items():
        r,p=prior[key]
        q,y=after[key]
        assert rank==r==before[key][0] and 0<y[3]<=p[3]==x[3]==before[key][1][3]
        close(x[5:8],p[4:7])
        close(x[8:11],p[7:10]+(np.array([boost/2,boost,0]) if step==5 else 0.))
        close(x[11:14],p[10:13])
        close(x[14:17],x[8:11]+x[4]*.5*x[11:14])
        delta=x[4]*x[14:17]
        maxmove=max(maxmove,float(max(abs(delta))))
        close(x[17:20],(x[5:8]+delta)%1)
        close(before[key][1][4:],np.r_[x[17:20],x[14:17],x[20:23]])
        close(x[23:26],x[14:17]+x[4]*.5*x[20:23])
        close(y[4:10],np.r_[x[17:20],x[23:26]])
        if r!=q:
            moved.add(key)
            transfers+=1
        if max(abs(x[17:20]-x[5:8]))>.5:wrapped.add(key)
    prior=after
assert idx==len(pub)-1 and moved and wrapped and maxmove<=.5/32*(1+1e-12)
print(json.dumps(dict(stars=len(prior),sinks=int(inv[-1,-1]),migrations=transfers,
    migrating_stars=len(moved),wrapped_stars=len(wrapped),both=len(wrapped&moved),
    max_move_cells=32*maxmove,steps=steps,protected=counts.tolist(),leaves=mesh[:,[0,2,3]].tolist(),
    residual=float(np.max(abs(pub[:,5:7]))),remap_error=float(np.max(abs(remap[:,2:])))),indent=2))
