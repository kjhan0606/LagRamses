"""Bound DDO 133 NFW minimax error over continuous photometric offsets."""
from pathlib import Path
import sys
import numpy as np
from ddo133_anchor import read,inputs,R,RADII,M_PER_KPC,write_csv,halo_parameters,dm_v2
from ngc2403_external_halo import halo_structure,forward_stellar_mass


def continuous(star,r,b,v,s,n):
    ends=[halo_parameters(star,d,0.)[0] for d in (.15,-.15)]
    mass=np.geomspace(*ends,n+1)[:,None]
    radius,c=halo_structure(mass,0.)
    assert r.max()<radius.min() and np.all(np.diff(mass[:,0])>0)
    def residual(dc):
        return (np.sqrt(b+dm_v2(r,mass,radius,c*10**dc))-v)/s
    def optimize(relax):
        # At fixed concentration offset speeds increase with mass.
        # Bound each bin using the lower endpoint for overshoot and
        # the upper endpoint for undershoot, with a shared offset.
        def sides(dc):
            y=residual(dc)
            over=y.max(axis=1)
            under=-y.min(axis=1)
            return over,under
        lo=np.full((n+1-int(relax),1),-.11)
        hi=-lo
        for _ in range(36):
            mid=(lo+hi)/2
            if relax:
                # Evaluate both endpoints of each bin at its own offset.
                a=residual(np.vstack([mid,mid[-1:]]))[:-1].max(axis=1)
                z=-residual(np.vstack([mid[:1],mid]))[1:].min(axis=1)
            else:
                a,z=sides(mid)
            less=(a<z)[:,None]
            lo=np.where(less,mid,lo)
            hi=np.where(less,hi,mid)
        if relax:
            # Any point to the left of lo has at least under(lo) when
            # lo moved, and to the right of hi at least over(hi).
            a=residual(np.vstack([lo,lo[-1:]]))[:-1].max(axis=1)
            z=-residual(np.vstack([hi[:1],hi]))[1:].min(axis=1)
            return max(0.,np.maximum(a,z).min()-1e-9)
        value=np.maximum(*sides(mid))
        i=value.argmin()
        ds=np.log10(star/forward_stellar_mass(mass[i,0]))
        dc=mid[i,0]
        e=(np.sqrt(b+dm_v2(r,*halo_parameters(star,ds,dc)))-v)/s
        np.testing.assert_allclose(max(abs(e)),value[i],atol=1e-9)
        return value[i],ds,dc
    return optimize(True),*optimize(False)


def main(base,out):
    cases=read(base/'ddo133_parent_screen_1755010/products/scenarios.csv')
    errors=read(base/'ddo133_shellpower_1755737/products/errors.csv')
    previous=read(base/'ddo133_shiftmass_1755793/products/budget.csv')

    use=R>1.
    r=R[use]
    np.testing.assert_array_equal(RADII[use],[float(a['radius']) for a in errors])
    s=np.array([float(a['sigma']) for a in errors])
    rows=[]

    for key,g,q in inputs(base):
        if key['view']!=-1 or key['mesh']!='fine':
            continue
        b=g[use]*r*M_PER_KPC/1e6
        v=np.sqrt(q[use]*r*M_PER_KPC/1e6)

        grid=[c for c in cases if c['light']==key['light'] and float(c['ml'])==key['ml']]
        assert len(grid)==9
        star=float(grid[0]['stellar_msun'])
        discrete=min(max(abs(np.sqrt(b+dm_v2(r,*halo_parameters(star,float(c['ds']),float(c['dc']))))-v)/s)
                     for c in grid)
        for factor in (1.,.5,.25):
            prior=[a for a in previous if all(str(key[k])==a[k] for k in key) and float(a['factor'])==factor]
            assert len(prior)==9 and (discrete<=factor)==any(a['mode']=='unchanged' for a in prior)
        for n in (128,512,2048,8192):
            low,high,ds,dc=continuous(star,r,b,v,s,n)
            assert low<=high<=discrete+1e-8
            if not any(low<=z<high for z in (1.,.5,.25)):
                break
        rows.append(dict(**key,grid=discrete,lower=low,upper=high,ds=ds,dc=dc,bins=n))
    assert len(rows)==48
    out.mkdir()
    write_csv(out/'limits.csv',rows)
    for centre in ('iorio','p3'):
        part=[a for a in rows if a['origin']==centre]
        print(centre,'min lower',min(a['lower'] for a in part),'max upper',max(a['upper'] for a in part))
        for factor in (1.,.5,.25):
            print(factor,'grid continuous excluded open',sum(a['grid']<=factor for a in part),
                  sum(a['upper']<=factor for a in part),sum(a['lower']>factor for a in part),
                  sum(a['lower']<=factor<a['upper'] for a in part))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
