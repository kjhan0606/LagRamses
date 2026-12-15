"""Minimax projected-speed differences for spherical alternatives to DDO 47 QUMOND."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.integrate import quad
from ngc2403_external_halo import halo_parameters,halo_structure,dm_v2,M_PER_KPC,G,DARK_FRACTION,write_table
from rar_relative_angle import read


def burkert(x):
    return 2*np.log1p(x)+np.log1p(x*x)-2*np.arctan(x)


def envelope(r,b,q,sin,p):
    # rho = u(r) r^(p-3) with u nonnegative and nonincreasing.
    # M in units 1e9 solar, piecewise constant u gives piecewise linear M(r^p).
    x = (r/r[-1])**p
    k = r/(1e9*G)
    D = np.diff(np.eye(len(x)+1),axis=0)[:,1:]/np.diff(np.r_[0.,x])[:,None]
    def intervals(err):
        lo = ((np.maximum(q-err/sin,0)**2-b)*k).max(0).clip(min=0)
        hi = (((q+err/sin)**2-b)*k).min(0)
        return lo,hi
    def feasible(err):
        lo,hi = intervals(err)
        if np.any(lo>hi):
            return None
        # Least nondecreasing concave majorant of the lower mass bounds.
        xx = np.r_[0.,x]
        yy = np.maximum.accumulate(np.r_[0.,lo])
        hull = []
        for i in range(len(xx)):
            while len(hull)>1:
                j,l = hull[-2:]
                if (yy[l]-yy[j])*(xx[i]-xx[l])>(yy[i]-yy[l])*(xx[l]-xx[j]):
                    break
                hull.pop()
            hull.append(i)
        m = np.interp(x,xx[hull],yy[hull])
        return m if np.all(m<=hi) else None
    start,end = 0.,100.
    for _ in range(44):
        mid = (start+end)/2
        if feasible(mid) is None:
            start = mid
        else:
            end = mid
    m = feasible(end)
    slopes = D@m
    assert min(slopes)>-1e-9 and max(np.diff(slopes))<1e-9
    assert abs(np.max(abs(np.sqrt(b+m/k)-q))*sin-end)<1e-8
    # Independent linear feasibility test on either side of the reported threshold.
    for err,expect in ((end+1e-5,True),(end-1e-5,False)):
        if err<0:
            continue
        lo,hi = intervals(err)
        A = np.vstack([np.diff(D,axis=0),-D,np.eye(len(r)),-np.eye(len(r))])
        rhs = np.r_[np.zeros(2*len(r)-1),hi,-lo]
        ans = linprog(np.zeros(len(r)),A_ub=A,b_ub=rhs,method='highs',options={'primal_feasibility_tolerance':1e-9})
        assert ans.status==(0 if expect else 2), (end,err,ans.message)
    return end,m,slopes


def main(base,out):
    out.mkdir()
    dirs = [base/f'ddo47_outer_1756508_{i}/products' for i in range(6)]
    data = [row for d in dirs for row in read(d/'rings.csv')]
    meta = [row for d in dirs for row in read(d/'summary.csv')]
    prior = read(base/'ddo47_halo_1756536/products/summary.csv')
    rows,profiles = [],[]
    for u in (.03,.3,1.,10.,50.):
        np.testing.assert_allclose(burkert(u),quad(lambda t:4*t*t/((1+t)*(1+t*t)),0,u)[0],rtol=1e-9)
    for old in prior:
        key = {k:old[k] for k in ('inc','cells','ml','window')}
        def select(table,name):
            return [d for d in table if d['map']==name and all(d[k]==key[k] for k in ('inc','cells','ml'))]
        def both(k):
            return np.array([[float(d[k]) for d in select(data,n)] for n in ('NA','R')])
        start = 0 if key['window']=='outer' else 2
        r = both('r')[0,start:]
        q = both('vq')[:,start:]
        b = (both('bar')*both('r')*M_PER_KPC/1e6)[:,start:]
        sin = np.sin(np.deg2rad(float(key['inc'])))
        m0 = halo_parameters(float(select(meta,'NA')[0]['stars']),0.,0.)[0]
        def sizes(h):
            diff = (np.sqrt(b+h[...,None,:])-q)*sin
            return np.max(abs(diff),axis=(-1,-2)),np.linalg.norm(diff,axis=-1).max(-1)
        def nfw(dm,dc):
            mass = m0*10**dm
            radius,c = halo_structure(mass,dc)
            return dm_v2(r,mass[...,None],radius[...,None],c[...,None])
        old_v = nfw(np.array(float(old['dm'])),np.array(float(old['dc'])))
        np.testing.assert_allclose(sizes(old_v)[1],float(old['trial']),rtol=1e-10)
        for p,model in [(2,'cusp'),(3,'monotone')]:
            floor,m,slopes = envelope(r,b,q,sin,p)
            key[model] = floor
            for i,rad in enumerate(r):
                profiles.append(dict(**{k:old[k] for k in ('inc','cells','ml','window')},model=model,
                                     r=rad,mass_msun=m[i]*1e9,slope=slopes[i]))
        assert key['monotone']<=key['cusp']+1e-8
        # Expanded mass interval, concentration offsets, and physical Burkert core radii.
        dm,dc = np.meshgrid(np.linspace(-.8,1.2,201),np.linspace(-.6,.6,241))
        mass = m0*10**dm
        radius,_ = halo_structure(mass,0.)
        core = 10**np.linspace(-.5,1.5,241)[:,None]
        hcore = G*DARK_FRACTION*mass[...,None]/r*burkert(r/core[...,None])/burkert(radius/core)[...,None]
        for name,h in [('nfw',nfw(dm,dc)),('core',hcore)]:
            peak,norm = sizes(h)
            a = np.unravel_index(peak.argmin(),peak.shape)
            j = np.unravel_index(norm.argmin(),norm.shape)
            key[name+'_peak'] = peak[a]
            key[name+'_norm'] = norm[j]
            key[name+'_dm_at_norm'] = dm[j]
            key[name+'_shape_at_norm'] = dc[j] if name=='nfw' else core[j[0],0]
            key[name+'_edge'] = int(any(t in (0,n-1) for t,n in zip(j,norm.shape)))
            gap = 2*np.log10(q/np.sqrt(b+h[j]))[:,[0,len(r)//2,-1]]@[-.5,1.,-.5]
            key[name+'_gap_na'],key[name+'_gap_r'] = gap
            assert peak[a]+1e-8>=key['cusp' if name=='nfw' else 'monotone']
        key['old_norm'] = float(old['trial'])
        rows.append(key)
    assert len(rows)==24
    write_table(out/'summary.csv',rows)
    write_table(out/'witness.csv',profiles)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
