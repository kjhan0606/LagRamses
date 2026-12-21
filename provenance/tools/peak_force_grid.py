"""Two-radius matching of signed peculiar accelerations on the periodic grid."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.fft import irfftn, rfftn
from scipy.spatial import cKDTree
from peak_z9_gravity import fields, N, sphere, EPOCH, SHIFTS


def kernels(n, radius):
    dx = sphere(radius)
    norm = len(dx)*np.sqrt(np.mean(np.sum(dx**2,axis=1)))
    # Convolution uses the negative offset of the sampled neighbour.
    for i in range(3):
        k = np.zeros((n,n,n))
        k[tuple((-dx % n).T)] = -dx[:,i]/norm
        yield rfftn(k)


def aperture(g, k):
    return irfftn(sum(h*rfftn(f) for f,h in zip(g,k)))


def test():
    n = 16
    centre = np.array([15,0,3])
    for r in (2,4):
        dx = sphere(r)
        g = np.zeros((3,n,n,n))
        g[(slice(None),)+tuple(((centre+dx)%n).T)] = (np.array([3.,5.,7.])-dx).T
        val = aperture(g,list(kernels(n,r)))
        np.testing.assert_allclose(val[tuple(centre)],np.sqrt((dx**2).sum(1).mean()))
        np.testing.assert_allclose(aperture(g+12,list(kernels(n,r))),val,atol=1e-13)


def grids(epoch):
    data = {}
    meta = {}
    for model in ("q","l"):
        _,forces,meta[model] = fields(model,epoch)
        for radius in (2,4):
            k = list(kernels(N,radius))
            for name,g in forces.items():
                a = aperture(g,k)*1e12
                assert np.isfinite(a).all()
                data[model,name,radius] = a
            del k,g
        del forces
    np.testing.assert_allclose(meta["q"]["scale"],meta["l"]["scale"],rtol=1e-8,atol=0)
    out = []
    for r in (2,4):
        nl,nq = [data[t,"gas",r] for t in ("l","q")]
        ll = data["l","lcdm",r]
        out.append((nl,nq,ll,nq+(ll-nl),data["l","qumond",r],data["q","qumond",r]))
    return out,meta


def paired(x,y,t):
    return (x>0)&(y>0)&(x<=t*y)&(y<=t*x)


def translated(grid,t):
    (l2,q2),(l4,q4) = [a[:2] for a in grid]
    # No positive match can exceed the other field's maximum times t.
    p = np.nonzero((l2>0)&(l4>0)&(l2<=t*q2.max())&(l4<=t*q4.max()))
    v2,v4 = l2[p],l4[p]
    p = tuple(m.astype(np.int32) for m in p)
    def count(offset):
        j = tuple((a+int(s))%N for a,s in zip(p,offset))
        ok = paired(v2,q2[j],t)
        return np.count_nonzero(paired(v4[ok],q4[tuple(a[ok] for a in j)],t))
    shifts = np.random.default_rng(1799360).choice(N**3-1,127,replace=False)+1
    offsets = np.column_stack(np.unravel_index(np.r_[0,shifts],(N,)*3))
    counts = np.array([count(s) for s in offsets])
    np.savetxt("shifts.csv",np.column_stack([offsets,counts]),fmt="%d",delimiter=",",
               header="dx,dy,dz,matches",comments="")
    return counts


def quantiles(x):
    return np.percentile(x,[10,50,90]).tolist() if len(x) else []


def compare(x):
    # x has axes site, radius, and field (NL, NQ, LL, QL, LQ, QQ).
    good = (x>0).all(axis=(1,2))
    z = x[good]
    native = (x[:,:,[2,5]]>0).all(axis=(1,2))
    d = x[native,:,5]-x[native,:,2]
    def change(q,l,bq,bl):
        ratio = (z[:,:,q]/z[:,:,bq])/(z[:,:,l]/z[:,:,bl])
        return np.log10(ratio[:,1]/ratio[:,0])
    diff = np.column_stack([change(5,2,1,0),change(4,2,0,0),change(5,3,1,1)])
    return dict(n=len(x),native_inward=int(native.sum()),q_greater_both=int((d>0).all(1).sum()),
                l_greater_both=int((d<0).all(1).sum()),all_inward=len(z),
                changes_p10_p50_p90=[quantiles(col) for col in diff.T],
                increases=(diff>0).sum(0).tolist(),all_positive=int((diff>0).all(1).sum()),
                all_negative=int((diff<0).all(1).sum()),
                common_gas_opposite=int((diff[:,1]*diff[:,2]<0).sum()))


test()
old = json.loads(Path("prior.json").read_text())
mode, = sys.argv[1:]
assert old["mode"]==mode
epoch = {"early":.02000715729523397,"late":EPOCH}[mode]
assert abs(old["epoch"]-epoch)<1e-13
grid,meta = grids(epoch)
p = np.loadtxt("positions.tsv",skiprows=1,usecols=(2,3,4),dtype=int)
assert len(p)==old["positions"]==21918
err = 0.
with np.load("states.npz",allow_pickle=False) as z:
    for r,a in zip((2,4),grid):
        ref = z[f"r{r}"][:,8:14]
        got = np.column_stack([f[tuple(p.T)] for f in a])
        np.testing.assert_allclose(got,ref,atol=1.e-10,rtol=1.e-11)
        err = max(err,float(np.max(np.abs(got-ref))))
summary = dict(epoch=epoch,mode=mode,total=N**3,units="1e-12 m/s^2",max_error=err,
               verified=12*len(p),fields=meta,counts={})
for dex in (.01,.10,.03):
    m2,m4 = [paired(a[0],a[1],10**dex) for a in grid]
    joint = m2&m4
    idx = np.argwhere(joint)
    neighbours = np.array([joint[tuple(((idx+s)%N).T)] for s in SHIFTS]).sum(0)
    dist = cKDTree(idx,boxsize=N).query(idx,k=2)[0][:,1]
    summary["counts"][str(dex)] = dict(r2=int(m2.sum()),r4=int(m4.sum()),joint=len(idx),
                                      isolated=int(sum(dist>8)),neighbours=np.bincount(neighbours,minlength=7).tolist())
assert dex==.03
values = np.stack([np.column_stack([f[tuple(idx.T)] for f in a]) for a in grid],axis=1)
np.savez_compressed("matches.npz",xyz=idx,neighbours=neighbours,nearest=dist,values=values)
for key,mask in [("all",dist>=0),("isolated",dist>8),("stable",neighbours==6)]:
    summary[key] = compare(values[mask])
counts = translated(grid,10**dex)
assert counts[0]==len(idx)
summary["translated"] = dict(mean=float(counts[1:].mean()),p10_p50_p90=quantiles(counts[1:]),
                             ge=int(sum(counts[1:]>=counts[0])),n=len(counts)-1)
print(json.dumps(summary,indent=2,allow_nan=False))
