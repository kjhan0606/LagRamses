"""DDO 168 projected odd harmonics and conditional covariance of paired templates."""
from pathlib import Path
import sys
import numpy as np
from scipy.spatial import cKDTree
from ddo168_moments import fit,pressure,read,write_table,R,W,SCALE
from ddo168_components import classify


def profile(rad,r,I,s,h):
    out = []
    for x in np.array_split(rad,20):
        k = np.exp(-.5*((r-x[:,None])/h)**2)/np.maximum(r,.015)
        dk = (r-x[:,None])*k/h**2
        P = I*s**2
        out.append(-x*((dk@P)-(k@P)*dk.sum(1)/k.sum(1))/(k@I))
    return np.concatenate(out)


def bend(v):
    assert np.all(v>0)
    return W@np.log10(v**2/R)


def kernel(x,y):
    tree = cKDTree(np.column_stack((x,y)))
    sigma = 13.5*SCALE/np.sqrt(8*np.log(2))
    a = tree.sparse_distance_matrix(tree,4*sigma,output_type='coo_matrix')
    a.data = np.exp(-.5*(a.data/sigma)**2)
    return a.tocsr()


steady = sys.argv[3:] == ['--steady']
if steady:
    from ddo168_steady import tracer_slope,fitflow,report
    flows = []
bridge = steady or sys.argv[3:] == ['--bridge']
if bridge:
    from ddo168_bridge import predict, summarize
    predictions = []
base,out = map(Path,sys.argv[1:3] if bridge else sys.argv[1:])
out.mkdir()
z = np.load(base/'ddo168_components_1756387/products/fits.npz')
old = read(base/'ddo168_jointlines_1756429/products/cases.csv')
P = z['params']
valid = classify(P[0])[0]&classify(P[1])[0]
pair = P[:,:,3:9].reshape(2,-1,2,3)
pair = np.take_along_axis(pair,pair[:,:,:,1].argsort(2)[...,None],axis=2)
diff = np.max(abs(pair[0,:,:,1]-pair[1,:,:,1]),axis=1)
area = pair[:,:,:,0]*pair[:,:,:,2]
choice = (area/np.maximum(area.sum(2,keepdims=True),1e-30)).mean(0).argmax(1)
K = kernel(z['x'][valid],z['y'][valid])
reference=read(base/'ddo168_projected_1756468/products/cases.csv')
rows,scores=[],[]
from scipy.spatial.distance import cdist
xy=np.column_stack([z['x'][valid],z['y'][valid]])
assert len(xy)==2166
# Trial centroid errors, normalized to unit per-position variance.
beam=.95*np.exp(-2*np.log(2)*cdist(xy,xy,'sqeuclidean')/(13.5*SCALE)**2)
beam.flat[::len(xy)+1]+=.05
def score(y,q,h,C,use):
    idx=np.array([4*i+k for i in range(3) for k in use])
    # Remove a velocity offset and linear radial trend from the first cosine only.
    T=np.zeros((12,2))
    T[::4,0]=1
    T[::4,1]=R
    L=np.linalg.cholesky(C[np.ix_(idx,idx)])
    white=lambda v:np.linalg.solve(L,v[idx])
    B=white(T)
    def project(v):
        v=white(v)
        return v-B@np.linalg.lstsq(B,v,rcond=None)[0]
    dy,dq,dh=[project(v) for v in (y,q,h)]
    norm=np.linalg.norm
    return norm(dq-dh),norm(dy-dq),norm(dy-dh)

for j,inc in enumerate((57.,63.,69.)):
    dense = read(base/f'ddo168_dense_1756447_{j}/products/profiles.csv')
    assert all(float(d['inc'])==inc for d in dense)
    Y = z['y']/np.cos(np.deg2rad(inc))
    radius,theta = np.hypot(z['x'],Y),np.arctan2(Y,z['x'])
    r,t = radius[valid],theta[valid]
    projection = np.cos(t)*np.sin(np.deg2rad(inc))
    ann = np.min(abs(r[:,None]-R),axis=1)<.24

    # Use identical unweighted simultaneous order 0 through 3 fits in each annulus.
    A=np.zeros((12,len(t)))
    X=np.column_stack([np.ones_like(t)]+[fn(m*t) for m in (1,2,3) for fn in (np.cos,np.sin)])
    for l,x in enumerate(R):
        ok=abs(r-x)<.24
        A[4*l:4*l+4,ok]=np.linalg.pinv(X[ok])[[1,2,5,6]]
    np.testing.assert_allclose(A@X,np.tile(np.eye(7)[[1,2,5,6]],(3,1)),atol=1e-12)
    covariance={'iid':A@A.T,'beam':(A@beam)@A.T}
    def recover(los):
        v,_,_,cond = fit(r,t,np.ones_like(r),los,inc,.24,3)
        assert max(cond)<6
        return v
    np.testing.assert_allclose(recover(190+40*projection),40,atol=1e-10,rtol=0)
    for k,name in enumerate(('NA','R')):
        for cells in (256,512):
            data = [a for a in dense if a['map']==name and int(a['cells'])==cells]
            grid = np.array([float(d['r']) for d in data])
            np.testing.assert_array_equal(grid,np.arange(1,501)/100)
            idx = np.searchsorted(grid,R)
            speeds = {model:np.array([float(d[model]) for d in data]) for model in ('q','nfw')}
            for cut,tol in ((10,3),(25,3),(10,6),(25,6)):
                use = classify(P[0],cut)[2]&classify(P[1],cut)[2]&(diff<tol)
                a = P[k,:,:3].copy()
                a[use] = pair[k,use,choice[use]]
                I = a[:,0]*a[:,2]*valid
                flux = I[valid]
                denom = K@flux
                assert min(denom)>0
                observed = recover(a[valid,1])
                for h in (.25,.4):
                    for support in ('valid','zero'):
                        select = valid if support=='valid' else np.ones(len(I),bool)
                        inputs = radius[select],I[select],a[select,2],h
                        dp = profile(grid,*inputs)
                        if steady:
                            slope = np.interp(r,grid,tracer_slope(grid,*inputs))
                        np.testing.assert_allclose(dp[idx],pressure(*inputs)[0],atol=1e-9)
                        obs = bend(np.sqrt(observed**2+dp[idx]))
                        ref, = [d for d in old if d['map']==name and d['mode']=='shared' and float(d['inc'])==inc
                                and int(d['cut'])==cut and int(d['tolerance'])==tol and float(d['h'])==h
                                and d['support']==support]
                        np.testing.assert_allclose(obs,float(ref['bend']),atol=1e-11,rtol=0)
                        for model,v in speeds.items():
                            intrinsic = bend(v[idx])
                            if cells==512:
                                field = 'q_res' if model=='q' else 'halo_res'
                                np.testing.assert_allclose(obs-intrinsic,float(ref[field]),atol=1e-11,rtol=0)
                            v2 = np.interp(r,grid,v*v-dp)
                            bad = (r>grid[-1])|(r<grid[0])|(v2<=0)
                            assert not bad[ann].any()
                            frac = (K@(flux*bad))/denom
                            # Unsupported neighbours are removed from both sums.
                            los = projection*np.sqrt(np.maximum(0,v2))
                            mixed = (K@(flux*los*(~bad)))/(K@(flux*(~bad))+1e-60)
                            sampled = bend(np.sqrt(recover(los)**2+dp[idx]))
                            smeared = bend(np.sqrt(recover(mixed)**2+dp[idx]))
                            key=dict(inc=inc,map=name,cells=cells,cut=cut,tol=tol,h=h,support=support)
                            prev=reference[len(rows)//3]
                            assert prev['model']==model and all(str(v)==prev[k] for k,v in key.items())
                            np.testing.assert_allclose([obs,smeared],[float(prev[x]) for x in ('obs','mixed')],rtol=0,atol=1e-10)
                            y=A@(a[valid,1]-190.)
                            sign=np.sign(y[0])
                            assert np.all(sign*y[::4]>0)
                            y*=sign
                            m=A@mixed
                            if steady:
                                flows.append(fitflow(key,model,R,r,t,A,K,flux*(~bad),y,m,slope))
                            if bridge:
                                predictions.append(predict(key,model,R,r,t,A,K,flux*(~bad),y,m))
                            np.testing.assert_allclose(y[::4],observed*np.sin(np.deg2rad(inc)),atol=1e-10)
                            np.testing.assert_allclose(m[::4],recover(mixed)*np.sin(np.deg2rad(inc)),atol=1e-10)
                            for l,x in enumerate(R):
                                row=dict(**key,model=model,radius=x,sign=sign)
                                for jh,tag in enumerate(('c1','s1','c3','s3')):
                                    row['obs_'+tag]=y[4*l+jh]
                                    row['model_'+tag]=m[4*l+jh]
                                rows.append(row)
                            if model=='q':
                                q=m.copy()
                                continue
                            for cov,C in covariance.items():
                                last=np.zeros(3)
                                for label,use in [('c1',[0]),('first',[0,1]),('joint',[0,1,2,3])]:
                                    result=np.array(score(y,q,m,C,use))
                                    assert np.all(result>=last-1e-9)
                                    if label=='c1':
                                        sigma=np.sqrt(W@C[::4,::4]@W)
                                        np.testing.assert_allclose(result[0],abs(W@(q-m)[::4])/sigma,atol=1e-10)
                                    inc3=np.sqrt(np.maximum(0,result**2-last**2))
                                    scores.append(dict(**key,cov=cov,mode=label,gap=result[0],
                                        q_res=result[1],halo_res=result[2],gap_added=inc3[0],
                                        q_added=inc3[1],halo_added=inc3[2],
                                        rms3_obs=np.sqrt(np.mean(y[2::4]**2+y[3::4]**2)),
                                        rms3_gap=np.sqrt(np.mean((q-m)[2::4]**2+(q-m)[3::4]**2)),
                                        rms3_q=np.sqrt(np.mean((y-q)[2::4]**2+(y-q)[3::4]**2)),
                                        rms3_halo=np.sqrt(np.mean((y-m)[2::4]**2+(y-m)[3::4]**2))))
                                    last=result
assert len(rows)==1152 and len(scores)==1152
if steady:
    report(flows,out,write_table)
if bridge:
    summarize(predictions,out,write_table)
write_table(out/'rings.csv',rows)
write_table(out/'scores.csv',scores)
for inc in (57,63,69):
    for mode in ('c1','first','joint'):
        group=[x for x in scores if x['inc']==inc and x['cov']=='beam' and x['cells']==512 and x['mode']==mode]
        assert len(group)==32
        print(inc,mode,' '.join(f"{k}={min(x[k] for x in group):.5g},{max(x[k] for x in group):.5g}"
              for k in ('gap','gap_added','q_res','halo_res','rms3_obs','rms3_gap','rms3_q','rms3_halo')))
