"""Replay the stellar velocity gate at a shared proper scale at step index 2."""
from pathlib import Path
import json
import sys
import numpy as np

parent,live=map(Path,sys.argv[1:])
close=np.testing.assert_allclose


def moment(m,v):
    mean=np.average(v,axis=0,weights=m)
    dv=v-mean
    return mean,(dv.T*m)@dv/m.sum()


def audit(path,level):
    sites=np.array([list(map(float,line.split()[1:])) for line in
                    (path/'run.log').read_text().splitlines()
                    if line.split()[:2]==['RAR_SINK_SITE_V1','2']])
    n=8 if level==6 else 1
    assert sites.shape==(n,17) and np.all(sites[:,2]==level)
    a=sites[0,6]
    assert np.all(sites[:,6]==a)
    # Match pre-existing stars to the post-return mass by immutable ID.
    # Stars formed at the end of this same step do not enter the search.
    step=np.loadtxt(path/'particle_step_00002.tsv')
    end=np.loadtxt(path/'particles_epoch_00006.tsv')
    index={int(row[1]):row for row in end}
    assert len(index)==len(end)
    joined=np.array([index[int(row[1])] for row in step])
    close(joined[:,4:7],step[:,17:20],atol=1e-14,rtol=0)
    close(joined[:,7:10],step[:,23:26],atol=1e-14,rtol=0)
    cube=np.floor(joined[:,4:7]*32).astype(int)-16
    chosen=((cube>=0)&(cube<2)).all(1)
    m=joined[chosen,3]
    v=joined[chosen,7:10]*(16*float(np.float32(67.36))/a)
    ids=cube[chosen]@np.array([1,2,4]) if n==8 else np.zeros(len(m),int)
    assert len(m)==int(sites[:,4].sum())
    mean,cov=moment(m,v)
    within=np.zeros((3,3))
    between=np.zeros_like(within)
    sig=[]
    for k in range(n):
        w=ids==k
        u,C=moment(m[w],v[w])
        frac=m[w].sum()/m.sum()
        within+=frac*C
        between+=frac*np.outer(u-mean,u-mean)
        sig.append(np.sqrt(C.diagonal()))
    close(cov,within+between,rtol=1e-10,atol=1e-10)
    sig=np.array(sig)
    order=np.argsort(sig[:,0])
    recorded=sites[np.argsort(sites[:,8])]
    print(path, sig[order][0],recorded[0,8:11],file=sys.stderr)
    close(sig[order],recorded[:,8:11],rtol=1e-7,atol=1e-9)
    np.testing.assert_array_equal(recorded[:,5],sig[order].max(1)>20.)
    return dict(a=a,particles=len(m),mass=m.sum(),width_kpc=1000*a,
                native_max=sig.max(1).tolist(),passes=int(sites[:,5].sum()),
                pooled_sigma=np.sqrt(cov.diagonal()).tolist(),
                within_sigma=np.sqrt(within.diagonal()).tolist(),
                between_sigma=np.sqrt(between.diagonal()).tolist(),
                between_x_fraction=between[0,0]/cov[0,0])


report={key:audit(folder/'seed',lev) for key,folder,lev in
        [('original',parent,5),('extended',live/'l5',5),('nested',live/'l6',6)]}
assert len({r['a'] for r in report.values()})==1
print(json.dumps(report,allow_nan=False,indent=2))
