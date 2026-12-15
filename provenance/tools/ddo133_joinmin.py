"""Minimum NFW join radius at fixed marginal errors, including joins inside the data."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from ddo133_anchor import read,inputs,R,RADII,M_PER_KPC,write_csv,halo_parameters,dm_v2,envelope


def minimum(r,b,v,s,h,r200):
    nfw=dm_v2(r,*h)
    lo=r*(np.maximum(v-s,0)**2-b)
    hi=r*((v+s)**2-b)
    def test(a,check=False):
        interior=r<a
        m=r*nfw
        if not np.all(((m>=lo)&(m<=hi))|interior):
            return None
        if not interior.any():
            return m
        # Outside the join the enclosed mass and its derivative are fixed.
        end=a*dm_v2(a,*h)
        t=h[2]*a/h[1]
        slope=end*t**2/(3*a**3*(1+t)**2*(np.log1p(t)-t/(1+t)))
        x=np.r_[r[interior]**3,a**3]
        low=np.r_[lo[interior],end]
        high=np.r_[hi[interior],end]
        mass=envelope(np.r_[0.,x],low-slope*x,True)+slope*x
        ok=np.all(mass<=high+1e-9)
        if check:
            # Independent feasibility in shell densities. Require the final
            # shell to be at least as dense as the local NFW exterior.
            A=np.tril(np.ones((len(x),len(x))))*np.diff(np.r_[0.,x])
            D=np.diff(np.eye(len(x)),axis=0)
            res=linprog(np.zeros(len(x)),A_ub=np.vstack([A,-A,D]),
                        b_ub=np.r_[high,-low,np.zeros(len(D))],
                        bounds=[(0,None)]*len(D)+[(slope,None)],method='highs')
            assert res.status==(0 if ok else 2),(res.message,a,ok)
        if not ok:
            return None
        m[interior]=mass[:-1]
        return m

    left,right=0.,r200
    if test(0.) is not None:
        right=0.
    else:
        assert test(right) is not None
        for _ in range(32):
            mid=(left+right)/2
            if test(mid) is None:
                left=mid
            else:
                right=mid
        assert test(max(0,left-1.e-4),True) is None
    assert test(right+1.e-4,True) is not None
    m=test(right)
    speed=np.sqrt(b+m/r)
    assert max(abs(speed-v)/s)<1+1e-7
    return left,right,speed


def ident(a):
    return tuple(str(a[k]) for k in ('origin','ml','light','gas','pa','ds','dc'))


def main(base,out):
    cases=read(base/'ddo133_parent_screen_1755010/products/scenarios.csv')
    errors=read(base/'ddo133_shellpower_1755737/products/errors.csv')
    previous=read(base/'ddo133_anchor_1755767/products/limits.csv')
    old={(ident(a),float(a['fraction'])):a for a in previous}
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
            prior=0.
            for factor in (1.,.5,.25):
                left,right,fit=minimum(r,b,v,s*factor,h,radius)
                assert right>=prior-1e-7
                prior=right
                tag=dict(**key,ds=ds,dc=dc,factor=factor)
                if factor==1.:
                    for f in (.055,.075,.1,.15,.2,.3,.5,1.):
                        ref=old.pop((ident(tag),f))
                        if float(ref['witness_max_sigma'])<=1:
                            assert right<=radius*f+1e-7
                        if float(ref['gap'])>max(s)+1e-7:
                            assert left>radius*f-1e-7
                rows.append(dict(**tag,lo_kpc=left,hi_kpc=right,fraction=right/radius,
                                 beyond_last=right>r[-1],n_interior=sum(r<right)))
                for a,y,z in zip(RADII[use],v,fit):
                    witness.append(dict(**tag,arcsec=a,qumond=y,halo=z))
    assert len(rows)==1296 and not old
    out.mkdir()
    write_csv(out/'joins.csv',rows)
    write_csv(out/'witness.csv',witness)
    print('centre factor min median max fraction, median max kpc, counts 0 .055 .075 .10 .15 beyond_last')
    for centre in ('iorio','p3'):
        for factor in (1.,.5,.25):
            part=[a for a in rows if a['origin']==centre and a['factor']==factor]
            x=np.array([a['fraction'] for a in part])
            k=np.array([a['hi_kpc'] for a in part])
            assert len(x)==216
            print(centre,factor,min(x),np.median(x),max(x),np.median(k),max(k),
                  *(sum(x<=f) for f in (0,.055,.075,.10,.15)),sum(k>r[-1]))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
