"""Keep positions fixed across smoothing widths. Report spatial variability."""
import json
import numpy as np

def describe(t):
    if not len(t):
        return dict(n=0)
    return dict(n=len(t), median_outer=np.median(t[:,:,1],axis=0).tolist(),
                positive_all=int(np.all(t[:,:,2]>0,axis=1).sum()),
                negative_all=int(np.all(t[:,:,2]<0,axis=1).sum()),
                positive_fraction=np.mean(t[:,:,2]>0,axis=0).tolist())

out={}
with np.load('metrics.npz',allow_pickle=False) as records:
    for name,size in [('l',13610),('q',54),('random',8192)]:
        xyz,t,idx,d=(records[name+'_'+k] for k in ('xyz','tsc','index','direct'))
        assert t.shape==(size,3,4) and d.shape==(min(size,128),3,4)
        assert len(np.unique(idx))==len(d)
        octant=(xyz>=128)@np.array([4,2,1])
        ok=np.all(t[:,:,3]==1,axis=1)
        same=np.all(d[:,:,3]==1,axis=1)&ok[idx]
        a,b=t[idx][same],d[same]
        blocks=[describe(t[ok&(octant==i)]) for i in range(8)]
        assert sum(z['n'] for z in blocks)==ok.sum()
        out[name]=dict(common=describe(t[ok]),octants=blocks,
                       tsc_paired=describe(a),direct_paired=describe(b),
                       any_sign_disagreement=int(np.any(a[:,:,2]*b[:,:,2]<0,axis=1).sum()))
        if name=='l':
            assert ok[11234]
            pilot=t[11234,:,1]
            out[name]['pilot_percentile']=(100*np.mean(t[ok,:,1]<=pilot,axis=0)).tolist()
print(json.dumps(out,allow_nan=False,indent=2))
