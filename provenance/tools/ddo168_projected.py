"""Recover circular model bends after pressure, projection, sampling and beam mixing."""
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


base,out = map(Path,sys.argv[1:])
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
rows,summary = [],[]
for j,inc in enumerate((57.,63.,69.)):
    dense = read(base/f'ddo168_dense_1756447_{j}/products/profiles.csv')
    assert all(float(d['inc'])==inc for d in dense)
    Y = z['y']/np.cos(np.deg2rad(inc))
    radius,theta = np.hypot(z['x'],Y),np.arctan2(Y,z['x'])
    r,t = radius[valid],theta[valid]
    projection = np.cos(t)*np.sin(np.deg2rad(inc))
    ann = np.min(abs(r[:,None]-R),axis=1)<.24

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
                            rows.append(dict(inc=inc,map=name,cells=cells,cut=cut,tol=tol,h=h,support=support,
                                             model=model,obs=obs,intrinsic=intrinsic,sampled=sampled,mixed=smeared,
                                             sampling=sampled-intrinsic,beam=smeared-sampled,residual=obs-smeared,
                                             missing=max(frac[ann])))
    for cells in (256,512):
        for model in speeds:
            group = [d for d in rows if d['inc']==inc and d['cells']==cells and d['model']==model]
            key = dict(inc=inc,cells=cells,model=model,n=len(group))
            for field in ('sampling','beam','mixed','residual','missing'):
                key[field+'_min'] = min(d[field] for d in group)
                key[field+'_max'] = max(d[field] for d in group)
            summary.append(key)
assert len(rows)==384
write_table(out/'cases.csv',rows)
write_table(out/'summary.csv',summary)
