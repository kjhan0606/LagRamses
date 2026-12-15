"""Minimum binned redistribution relative to an assigned NFW halo."""
from ngc2403_external_halo import G
from ddo133_joinmin import ident
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from ddo133_anchor import read,inputs,R,RADII,M_PER_KPC,write_csv,halo_parameters,dm_v2,envelope



def redistribute(r,b,v,s,h,a):
    # Variables are mass fractions in disjoint shells and absolute changes.
    radii=np.r_[r,a]
    ref=radii*dm_v2(radii,*h)
    total=ref[-1]
    ref=ref/total
    initial=np.diff(np.r_[0.,ref])
    volume=np.diff(np.r_[0.,(radii/a)**3])
    t=h[2]*a/h[1]
    slope=t**2/(3*(1+t)**2*(np.log1p(t)-t/(1+t)))
    lower=r*(np.maximum(v-s,0)**2-b)/total
    upper=r*((v+s)**2-b)/total
    n=len(ref)
    I=np.eye(n)
    cum=np.tril(np.ones_like(I))
    D=np.diff(I/volume[:,None],axis=0)
    D/=np.max(abs(D),axis=1)[:,None]
    C=cum[:-1]
    constraints=np.vstack([C,-C,D,-I[-1:]])
    rhs=np.r_[upper,-lower,np.zeros(n-1),-slope*volume[-1]]
    lhs=np.vstack([np.c_[constraints,np.zeros_like(constraints)],
                   np.c_[I,-I],np.c_[-I,-I]])
    sol=linprog(np.r_[np.zeros(n),np.full(n,.5)],A_ub=lhs,b_ub=np.r_[rhs,initial,-initial],
                A_eq=np.r_[np.ones(n),np.zeros(n)][None,:],b_eq=[1.],method='highs',
                options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert sol.success,sol.message
    mass=sol.x[:n]
    assert abs(mass.sum()-1)<1e-8 and max(constraints@mass-rhs)<1e-8
    change=np.cumsum(mass-initial)
    assert abs(sol.fun-.5*abs(mass-initial).sum())<1e-8 and max(abs(change))<=sol.fun+1e-8
    # Independent existence checks using the shifted mass envelope.
    def feasible(lo,hi):
        x=(radii/a)**3
        m=envelope(np.r_[0.,x],np.r_[lo,1.]-slope*x,True)+slope*x
        return np.all(m<=np.r_[hi,1.]+1e-10)
    assert feasible(lower,upper)
    below=feasible(lower,np.minimum(upper,ref[:-1]))
    above=feasible(np.maximum(lower,ref[:-1]),upper)
    unchanged=np.all((ref[:-1]>=lower)&(ref[:-1]<=upper))
    assert unchanged==(sol.fun<1e-9)
    if unchanged:
        mode='unchanged'
    elif below and above:
        raise AssertionError('Contradictory mass bounds')
    elif below:
        mode='deficit'
    elif above:
        mode='excess'
    else:
        mode='crossing'
    return mode,sol.fun,total/G,ref,np.cumsum(mass)


def main(base,out):
    cases=read(base/'ddo133_parent_screen_1755010/products/scenarios.csv')
    errors=read(base/'ddo133_shellpower_1755737/products/errors.csv')
    previous=read(base/'ddo133_joinmin_1755784/products/joins.csv')
    old={(ident(a),float(a['factor'])):a for a in previous}
    use=R>1.
    r=R[use]
    np.testing.assert_array_equal(RADII[use],[float(a['radius']) for a in errors])
    s=np.array([float(a['sigma']) for a in errors])
    rows=[]
    witness=[]
    for key,g,q in inputs(base):
        if key['view']!=-1 or key['mesh']!='fine':
            continue
        b=g[use]*r*M_PER_KPC/1e6
        v=np.sqrt(q[use]*r*M_PER_KPC/1e6)
        for c in cases:
            if c['light']!=key['light'] or float(c['ml'])!=key['ml']:
                continue
            ds,dc=float(c['ds']),float(c['dc'])
            h=halo_parameters(float(c['stellar_msun']),ds,dc)
            radius=float(c['r200c_kpc'])
            last=0.
            for factor in (1.,.5,.25):
                tag=dict(**key,ds=ds,dc=dc,factor=factor)
                previous=old.pop((ident(tag),factor))
                assert float(previous['fraction'])<.15
                mode,frac,total,ref,fit=redistribute(r,b,v,factor*s,h,.15*radius)
                assert frac>=last-1e-8 and (mode=='unchanged')==(float(previous['fraction'])==0)
                last=frac
                rows.append(dict(**tag,mode=mode,minimum_msun=total*frac,
                                 fraction_of_join_mass=frac,join_kpc=.15*radius))
                for rad,x,y in zip(np.r_[r,.15*radius],ref,fit):
                    witness.append(dict(**tag,kpc=rad,nfw_msun=total*x,fit_msun=total*y))
    assert len(rows)==1296 and not old
    out.mkdir()
    write_csv(out/'budget.csv',rows)
    write_csv(out/'profiles.csv',witness)
    print('centre factor dc counts unchanged deficit excess crossing median_msun median_fraction')
    for centre in ('iorio','p3','both'):
        for factor in (1.,.5,.25):
            for dc in (None,-.11,0.,.11):
                if dc is not None and centre!='both':
                    continue
                part=[a for a in rows if (centre=='both' or a['origin']==centre)
                      and a['factor']==factor and (dc is None or a['dc']==dc)]
                print(centre,factor,dc,*(sum(a['mode']==m for a in part)
                      for m in ('unchanged','deficit','excess','crossing')),
                      np.median([a['minimum_msun'] for a in part]),
                      np.median([a['fraction_of_join_mass'] for a in part]))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
