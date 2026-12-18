"""Bound the worst signed separation of a single ring statistic across scenarios."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from ngc2403_mesh_shape import replace_fields,key
from ngc2403_joint_shape import model_profiles,ring_covariances,shape_coordinates,contrasts

def common(x):
    # Any convex average gives an upper bound on worst signed separation.
    # Its unit direction gives a feasible lower bound, independently checked.
    n=len(x)
    a=np.ones(n)/n
    gram=x@x.T/np.max(np.sum(x*x,axis=1))
    fit=minimize(lambda w:.5*w@gram@w,a,jac=lambda w:gram@w,
                 method='SLSQP',bounds=[(0.,1.)]*n,
                 constraints=dict(type='eq',fun=lambda w:w.sum()-1,jac=lambda w:np.ones(n)),
                 options=dict(ftol=1e-14,maxiter=5000))
    w=np.maximum(fit.x,0)
    w/=w.sum()
    point=w@x
    hi=np.linalg.norm(point)
    axis=point/hi
    lo=np.min(x@axis)
    assert hi>=lo-1e-10 and hi-lo<1e-4 and lo>0,(lo,hi,fit.message)
    return lo,hi,axis

lo,hi,_=common(np.array([[1.,1.],[1.,-1.],[2.,0.]]))
np.testing.assert_allclose([lo,hi],1.,atol=1e-6)
rings,halo=[np.genfromtxt(k+'.csv',delimiter=',',names=True) for k in ('rings','halo')]
with open('resolution.csv') as f:
    reference={key(r):r for r in csv.DictReader(f)}
assert len(reference)==270
profiles=[]
for mesh in (2048,4096):
    table=rings.copy()
    for ml in (.5,.7):
        replace_fields(table,json.loads(Path(f'mesh_{ml}.json').read_text()),ml,mesh)
    r,v,e,models=model_profiles(table,halo)
    profiles.append({(ml,s,c):(q,n) for ml,s,c,q,n in models if ml in (.5,.7)})
keys=sorted(profiles[0])
assert len(keys)==18 and keys==sorted(profiles[1])
q,n=np.array([[p[k] for k in keys] for p in profiles]).transpose(2,0,1,3)
seen=set()
with open('bounds.tsv','x') as f,open('weights.tsv','x') as g:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    weights=csv.writer(g,delimiter='\t',lineterminator='\n')
    w.writerow('width origin corr scenarios lower upper min_individual max_individual max_grid_shift max_grid_shift_over_fine'.split())
    weights.writerow('width origin corr scenarios radius_kpc weight_per_dex'.split())
    for width,origin in [(0,0),(2,0),(2,1),(4,0),(4,2)]:
        W,_=contrasts(r,width or None,origin)
        for corr,C in ring_covariances(r,2*e/(np.log(10)*v)).items():
            T=shape_coordinates(W,np.linalg.cholesky(C))
            delta=(q-n)@T.T
            norms=np.linalg.norm(delta,axis=2)
            for i,k in enumerate(keys):
                label=(width,origin,*k,corr)
                row=reference[label]
                seen.add(label)
                np.testing.assert_allclose(norms[:,i],[float(row['model_distance_'+s]) for s in ('125pc','62p5pc')],rtol=1e-8)
            drift=np.linalg.norm(delta[1]-delta[0],axis=1)
            independent=np.vstack([(q[i,[0,9],None,:]-n[i,None,:,:]).reshape(-1,len(r))@T.T for i in (0,1)])
            assert independent.shape==(72,len(T))
            for index in range(2):
                assert keys[9*index][0]==(.5,.7)[index]
                np.testing.assert_array_equal(q[:,index*9:(index+1)*9],np.repeat(q[:,[9*index]],9,axis=1))
            for name,X in [('independent_ml',independent),('fine',delta[1]),('matched',delta.reshape(-1,len(T))),
                           ('crossed',((q[:,None]-n[None,:])@T.T).reshape(-1,len(T)))]:
                lo,hi,u=common(X)
                d=np.linalg.norm(X,axis=1)
                w.writerow([width,origin,corr,name,lo,hi,d.min(),d.max(),drift.max(),max(drift/norms[1])])
                if name in ('matched','independent_ml'):
                    a=u@T
                    np.testing.assert_allclose(a@C@a,1.,atol=1e-10)
                    np.testing.assert_allclose([a.sum(),a@np.log10(r)],0,atol=1e-9)
                    np.testing.assert_allclose(np.min(X@u),lo,atol=1e-10)
                    weights.writerows([width,origin,corr,name,x,b] for x,b in zip(r,a))
assert seen==set(reference)
