"""NGC 1744 HI quadrupole changes at common resolution, without velocity data."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from ngc1744_beam_null import covariance
from ngc1744_histories import R, grids, read, save, measure, distances


def smooth(p,weights,target,cov,cut):
    # Source pixels outside the HI mask contribute zero. Keep the kernel
    # normalization constant in the sky plane, including near mask boundaries.
    T = np.linalg.inv(np.linalg.cholesky(cov)).T
    D = cKDTree(target@T).sparse_distance_matrix(cKDTree(p@T),cut,output_type='coo_matrix')
    D.data = np.exp(-.5*D.data**2)
    return D@weights


def moments(p,m):
    r = np.linalg.norm(p,axis=1)
    phase = np.exp(2j*np.arctan2(p[:,1],p[:,0]))
    ans = []
    for a in R:
        k = (r>=a-8)&(r<a+8)
        assert m[k].sum()>0
        ans.append(2*np.average(phase[k],weights=m[k]))
    return np.array(ans)


def maps(gas,beam):
    b = {v['configuration']:covariance(v) for v in json.loads(beam.read_text())['maps']}
    cov = b['r10_t00']-b['r00_t00']
    def load(name):
        with np.load(gas/(name+'.npz')) as z:
            p = np.column_stack([z['major_arcsec'],z['minor_arcsec']])
            r = np.linalg.norm(p,axis=1)
            k = (r>=112)&(r<208) if name=='r10_t00' else np.ones(len(r),bool)
            return p[k],np.column_stack((z['hi_msun'],z['signed_hi_msun']))[k]
    p,w = load('r00_t00')
    q,y = load('r10_t00')
    sm = smooth(p,w,q,cov,5.)
    ref = smooth(p,w,q,cov,6.)
    result = {}
    for j,label in enumerate(('positive','signed')):
        result['native_'+label] = moments(q,y[:,j])
        result['matched_'+label] = moments(q,sm[:,j])
        np.testing.assert_allclose(result['matched_'+label],moments(q,ref[:,j]),atol=1e-5,rtol=0)
    return result


def norm(z):
    return np.sqrt(np.mean(abs(z)**2,axis=-1))


def main(parent,gas,beam,out):
    out.mkdir()
    targets = maps(gas,beam)
    obs = targets['native_positive']
    shifts = {k:norm(v-obs) for k,v in targets.items()}
    radius = max(shifts.values())
    print('quadrupole changes',shifts)
    save(out/'targets.csv',[dict(name=k,r=r,c=z.real,s=z.imag)
         for k,v in targets.items() for r,z in zip(R,v)])
    hist = [(w,t) for w in (0,10,20) for t in range(10,181,10)]
    tab = {(v['grid'],v['law'],int(v['pattern']),int(v['myr']),float(v['r'])):v
           for v in read(parent/'rings.csv')}
    assert len(tab)==2052
    rows,limits,summary = [],[],[]
    for grid in grids:
        def data(law,w,t):
            d = [tab[grid,law,w,t,r] for r in R]
            def pair(key):
                return np.array([complex(float(v[key+'_c']),float(v[key+'_s'])) for v in d])
            np.testing.assert_allclose(pair('obs'),obs,atol=1e-14,rtol=0)
            return pair('model'),np.array([[float(v[k]) for k in ('live1','live3c','live3s')] for v in d])
        model,vel,allowed = {},{},{}
        for l in 'qh':
            m,v = zip(*(data(l,*p) for p in hist))
            model[l],vel[l] = np.stack(m),np.stack(v)
            e = norm(model[l]-obs)
            best = e.argmin()
            # A new winner must at least tie the original winner.
            separation = norm(model[l]-model[l][best])
            need = np.divide(e**2-e[best]**2,2*separation,out=np.zeros_like(e),where=separation>0)
            allowed[l] = np.where(need<=radius+1e-12)[0]
            for j,(w,t) in enumerate(hist):
                limits.append(dict(grid=grid,law=l,pattern=w,myr=t,error=e[j],
                                   min_shift_to_tie=need[j],retained=int(j in allowed[l])))
        def gap(i,j):
            return distances(measure(vel['q'][i],vel['h'][j],np.ones(6,bool)))
        for k,z in targets.items():
            err = [norm(model[l]-z) for l in 'qh']
            i,j = [v.argmin() for v in err]
            assert i in allowed['q'] and j in allowed['h']
            shape,third = gap(i,j)
            if k=='native_positive':
                base, = [v for v in read(parent/'selected.csv') if v['grid']==grid and v['omitted']=='none']
                np.testing.assert_allclose([shape,third],[float(base['live_shape']),float(base['live_third'])],atol=1e-12)
            rows.append(dict(grid=grid,map=k,shift=shifts[k],q_pattern=hist[i][0],q_age=hist[i][1],
                             h_pattern=hist[j][0],h_age=hist[j][1],q_error=err[0][i],h_error=err[1][j],
                             shape=shape,third=third))
            print(grid,k,hist[i],hist[j],shape,third)
        pairs = [(gap(i,j)[1],i,j) for i in allowed['q'] for j in allowed['h']]
        low,i,j = min(pairs)
        high = max(pairs)[0]
        summary.append(dict(grid=grid,radius=radius,nq=len(allowed['q']),nh=len(allowed['h']),
                            lower=low,upper=high,q_pattern=hist[i][0],q_age=hist[i][1],
                            h_pattern=hist[j][0],h_age=hist[j][1]))
        print(grid,'conservative',len(pairs),low,high,hist[i],hist[j])
    save(out/'selected.csv',rows)
    save(out/'limits.csv',limits)
    save(out/'bounds.csv',summary)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
