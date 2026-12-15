"""Join declining spherical shells to an externally assigned NFW exterior."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from ddo133_shellbound import inputs,envelope,solve,R,RADII,M_PER_KPC,write_csv
from ngc2403_external_halo import halo_parameters,dm_v2,DARK_FRACTION,G


def anchored(r,b,v,h,a,check):
    # m=GM, x=r^3. Subtract the tangent slope at the joining radius.
    # The residual must be increasing and concave through a fixed endpoint.
    assert a>r[-1]
    ma=a*dm_v2(a,*h)
    t=h[2]*a/h[1]
    slope=ma*t**2/(3*a**3*(1+t)**2*(np.log1p(t)-t/(1+t)))
    x=np.r_[0.,r**3,a**3]
    end=ma-slope*a**3
    def limits(e):
        low=r*(np.maximum(0,v-e)**2-b)-slope*r**3
        high=r*((v+e)**2-b)-slope*r**3
        return np.r_[low,end],np.r_[high,end]
    def valid(e):
        low,high=limits(e)
        m=envelope(x,low,True)
        return np.all(m<=high+1e-9),m
    lower=0.
    upper=max(abs(np.sqrt(b+dm_v2(r,*h))-v))+1e-6
    assert valid(upper)[0]
    if valid(0.)[0]:
        upper=0.
    else:
        for _ in range(36):
            mid=(lower+upper)/2
            if valid(mid)[0]:
                upper=mid
            else:
                lower=mid
    m=valid(upper)[1]+slope*x[1:]
    rho=np.diff(np.r_[0.,m])/np.diff(x)
    assert abs(m[-1]-ma)<1e-7 and max(np.diff(rho))<1e-7 and rho[-1]>=slope-1e-8
    speed=np.sqrt(b+m[:-1]/r)
    assert abs(max(abs(speed-v))-upper)<1e-7
    if check:
        A=np.minimum.outer(x[1:],x[1:])
        for e in [upper+1e-4]+([upper-1e-4] if upper>1e-4 else []):
            low,high=limits(e)
            test=linprog(np.zeros(len(A)),A_ub=np.vstack([A,-A]),b_ub=np.r_[high,-low],method='highs')
            assert test.status==(0 if e>upper else 2),(test.message,e,upper)
    return upper,speed


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main(base,out):
    cases=read(base/'ddo133_parent_screen_1755010/products/scenarios.csv')
    err=read(base/'ddo133_shellpower_1755737/products/errors.csv')
    use=R>1.
    r=R[use]
    np.testing.assert_array_equal(RADII[use],[float(x['radius']) for x in err])
    s=np.array([float(x['sigma']) for x in err])
    fractions=(.055,.075,.1,.15,.2,.3,.5,1.)
    rows=[]
    for key,g,q in inputs(base):
        if key['view']!=-1 or key['mesh']!='fine':
            continue
        b=g[use]*r*M_PER_KPC/1e6
        v=np.sqrt(q[use]*r*M_PER_KPC/1e6)
        free=solve(r,b,v,True)[0]
        for c in cases:
            if c['light']!=key['light'] or float(c['ml'])!=key['ml']:
                continue
            ds,dc=float(c['ds']),float(c['dc'])
            h=halo_parameters(float(c['stellar_msun']),ds,dc)
            radius=float(c['r200c_kpc'])
            np.testing.assert_allclose(radius*dm_v2(radius,*h)/(G*DARK_FRACTION),
                                       float(c['m200c_msun']),rtol=1e-8)
            nfw=max(abs(np.sqrt(b+dm_v2(r,*h))-v))
            last=nfw
            for f in fractions:
                gap,speed=anchored(r,b,v,h,radius*f,ds==dc==0 and f in (.055,.1,1.))
                assert free-1e-7<=gap<=last+1e-7
                last=gap
                rows.append(dict(**key,ds=ds,dc=dc,fraction=f,join_kpc=f*radius,
                                 nfw=nfw,free=free,gap=gap,within_peak=gap<=free+1e-6,
                                 witness_max_sigma=max(abs(speed-v)/s)))
    assert len(rows)==432*len(fractions)
    out.mkdir()
    write_csv(out/'limits.csv',rows)
    for centre in ('iorio','p3'):
        print(centre,'fraction min median max n_free n_witness_within_errors')
        for f in fractions:
            subset=[a for a in rows if a['origin']==centre and a['fraction']==f]
            assert len(subset)==216
            gap=[a['gap'] for a in subset]
            print(f,min(gap),np.median(gap),max(gap),sum(a['within_peak'] for a in subset),
                  sum(a['witness_max_sigma']<=1 for a in subset))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
