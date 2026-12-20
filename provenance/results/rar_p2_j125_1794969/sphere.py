"""Blind finite-radius feasibility of spherical haloes for the archived WALLABY forces."""
from collections import defaultdict
import csv
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))

def write(name,rows):
    with open(name+'.csv','x') as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)

@lru_cache(None)
def constraints(r,declining):
    """Given lower enclosed masses L, require D L <= U[at]. Origin has zero mass."""
    x = np.r_[0.,np.asarray(r)**3]
    ident = np.eye(len(x))[:,1:]
    rules = [(ident[i],j-1,'order',f'{i}-{j}') for i,j in combinations(range(len(x)),2)]
    if declining:
        for i,j,k in combinations(range(len(x)),3):
            w = (x[k]-x[j])/(x[k]-x[i])
            rules.append((w*ident[i]+(1-w)*ident[k],j-1,'chord',f'{i}-{j}-{k}'))
    mat, at, kind, indices = zip(*rules)
    return np.array(mat),np.array(at),kind,indices

def profile(r,lower,declining):
    x = np.r_[0.,r**3]
    y = np.r_[0.,np.maximum(lower,0)]
    if declining:
        hull = []
        for j in range(len(x)):
            while len(hull)>1:
                a,b = hull[-2:]
                if (y[b]-y[a])*(x[j]-x[b]) > (y[j]-y[b])*(x[b]-x[a]):
                    break
                hull.pop()
            hull.append(j)
        y = np.interp(x,x[hull],y[hull])
    y = np.maximum.accumulate(y)
    slopes = np.diff(y)/np.diff(x)
    assert slopes.min()>=0
    if declining:
        assert np.diff(slopes).max() < 1e-9*max(1.,max(slopes))
    return y[1:],slopes

def lp(r,bary,target,tol,declining):
    # Direct shell fit using sums of uniform spheres or nonnegative shell masses.
    volume = r**3
    m = np.minimum.outer(volume,volume)/volume[None,:] if declining else np.tri(len(r))
    A = m/(target*r*r)[:,None]
    cap = np.r_[(1+tol)**2-bary/target, bary/target-max(0.,1-tol)**2]
    result = linprog(np.zeros(len(r)),A_ub=np.vstack([A,-A]),b_ub=cap,method="highs",
                     options={'primal_feasibility_tolerance':1.e-9})
    assert result.status in (0,2),result.message
    return result.status==0

def solve(r,b,q,declining,verify):
    # Accelerations in 1e-10 m/s^2 and radii in beams. A common distance cancels.
    assert np.all(q>0) and np.all(np.diff(r)>0) and r[0]>0
    D,at,kind,indices = constraints(tuple(r),declining)
    def bounds(e):
        return r*r*(q*max(0.,1-e)**2-b),r*r*(q*(1+e)**2-b)
    def defect(e):
        l,u = bounds(e)
        return (D@np.maximum(l,0.)-u[at])/(r*r*q)[at]
    eps = 0.
    if defect(0.).max()>1e-12:
        lo,hi=0.,1.
        while defect(hi).max()>0:
            hi*=2
            assert hi<128
        for _ in range(52):
            mid=(lo+hi)/2
            if defect(mid).max()>0:
                lo=mid
            else:
                hi=mid
        eps=hi
    m,rho=profile(r,bounds(eps)[0],declining)
    fit=b+m/r**2
    assert np.all(fit>=-1e-12)
    residual=np.sqrt(np.maximum(fit,0)/q)-1
    np.testing.assert_allclose(max(abs(residual)),eps,atol=3e-11,rtol=1e-10)
    if verify:
        assert lp(r,b,q,eps+1.e-6,declining)
        if eps>1.e-6:
            assert not lp(r,b,q,eps-1.e-6,declining)
    worst=int(np.argmax(defect(eps)))
    return eps,(kind[worst] if eps else 'exact'),(indices[worst] if eps else ''),m,rho,residual

def controls():
    r=np.arange(1.,6.)
    b=1/r
    for m in (r**3,np.ones_like(r),np.cumsum([1,2,2,2,2])):
        assert solve(r,b,b+m/r**2,True,True)[0]==0
    # A rising shell density with positive mass increments.
    for flag in (True,False):
        e=solve(r,b,b+r**2,flag,True)[0]
        assert (e>0)==flag
        assert solve(r,b,b+1/r**3,flag,True)[0]>0
        np.testing.assert_allclose(solve(r,b,.64*b,flag,True)[0],.25,atol=1.e-12)

def main():
    controls()
    inventory=read('rings')
    assert len(inventory)==10
    inventory.append(dict(name='WALLABY J132019-123420',batch='S4G',rings='10',qflag='hold'))
    models,results,shells,signed=[],[],[],[]
    for entry in inventory:
        name,tag,n=entry['name'],entry['batch'],int(entry['rings'])
        records=defaultdict(list)
        for row in read(tag):
            if row['name']!=name or float(row['radius_beams'])>=n:
                continue
            setup=('gas','case','bins','cutoff_beams') if tag=='S4G' else (
                'full_nmesh','full_box_beams','cell_beams','star_height_beams','gas_height_beams','taper_beams')
            records[('/'.join(row[k] for k in setup),row['prior'])].append(row)
        assert len(records)==(18 if tag=='S4G' else 8)
        r=np.arange(n)+.5
        fields={}
        for (setup,prior),group in sorted(records.items()):
            group.sort(key=lambda t:float(t['radius_beams']))
            np.testing.assert_array_equal([float(s['radius_beams']) for s in group],r)
            b,q=np.array([[float(t[key])*1e10 for key in ('g_baryon_m_s2','g_qumond_m_s2')] for t in group]).T
            assert np.isfinite(b).all() and np.isfinite(q).all()
            fields[setup,prior]=(b,q)
            models.append(dict(name=name,batch=tag,qflag=entry['qflag'],setup=setup,prior=prior,
                               rings=n,noninward=' '.join(str(j+1) for j in np.flatnonzero(q<=0))))
            for j in range(n):
                signed.append(dict(name=name,setup=setup,prior=prior,ring=j+1,arcsec=group[j]['radius_arcsec'],
                                   g_bar=b[j]*1e-10,g_q=q[j]*1e-10,g_extra=(q[j]-b[j])*1e-10))
        skip=2 if name=='WALLABY J125956-192430' else 0
        for (setup,prior),(_,q) in fields.items():
            np.testing.assert_array_equal(q<=0,np.arange(n)<skip)
            for (alt,other),(b,_) in fields.items():
                if alt!=setup:
                    continue
                for start in [skip,skip+1]:
                    x=r[start:]
                    assert len(x)>=2
                    for declining in (False,True):
                        e,kind,witness,m,rho,error=solve(x,b[start:],q[start:],declining,True)
                        support=' '.join(str(int(i)+start) if i!='0' else 'origin'
                                         for i in witness.split('-')) if witness else ''
                        key=dict(name=name,batch=tag,setup=setup,q_prior=prior,bar_prior=other,
                                 first_ring=start+1,n=len(x),family='declining' if declining else 'nonnegative')
                        results.append(dict(**key,minimum_speed_fraction=e,active_rule=kind,rings=support))
                        if declining and prior==other:
                            for j in range(len(x)):
                                shells.append(dict(**key,ring=start+j+1,r_beams=x[j],mass_scaled=m[j],
                                                   density_scaled=rho[j],speed_residual_fraction=error[j]))
    assert len(results)==784 and len(models)==98
    write('models',models)
    write('signed',signed)
    write('limits',results)
    write('shells',shells)
    summary=[]
    for entry in inventory:
        name=entry['name']
        first=min(t['first_ring'] for t in results if t['name']==name)
        for start in (first,first+1):
            row=dict(name=name,flag=entry['qflag'],first_ring=start,rings=int(entry['rings'])-start+1)
            for family in ('nonnegative','declining'):
                subset=[t for t in results if t['family']==family and t['name']==name and t['first_ring']==start]
                tied=[t['minimum_speed_fraction'] for t in subset if t['q_prior']==t['bar_prior']]
                row.update({family+'_exact':tied.count(0.),family+'_min':min(tied),family+'_max':max(tied),
                            family+'_free_min':min(t['minimum_speed_fraction'] for t in subset)})
            row['tied_profiles']=len(tied)
            summary.append(row)
    write('summary',summary)
    print('Verified',len(models),'profiles and',len(results),'fits. No rotation data.')

if __name__=='__main__':
    main()
