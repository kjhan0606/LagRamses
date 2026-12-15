"""Compare fixed inner DDO 47 profiles under different spherical continuations."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from ddo47_bounds import read, write_table, burkert, M_PER_KPC, G, DARK_FRACTION
from ngc2403_external_halo import halo_structure, nfw_f


def work(a, b, end):
    # Equal enclosed masses at end cancel the boundary term in integration by parts.
    m, dm = a
    p, dp = b
    assert np.isclose(m(end), p(end), rtol=1e-10)
    def integral(f):
        return quad(f, 0, end, epsrel=1e-10)[0]
    value = integral(lambda r: (m(r)**2-p(r)**2)/r**2)
    check = 2*integral(lambda r: (m(r)*dm(r)-p(r)*dp(r))/r)
    assert np.isclose(value, check, rtol=1e-7)
    return G/4*value*1.98847e43


def evaluate(ref, stars, data):
    key = {k:ref[k] for k in ('inc','cells','ml','window')}
    start = 0 if key['window']=='outer' else 2
    def values(k):
        return np.array([[float(d[k]) for d in data if d['map']==name and all(d[t]==key[t] for t in ('inc','ml','cells'))]
                         for name in ('NA','R')])[:,start:]
    r = values('r')[0]
    assert np.all(values('r')==r) and np.all(np.diff(r)>0)
    q = values('vq')
    b = values('bar')*r*M_PER_KPC/1e6
    def peak(m):
        return np.sin(np.deg2rad(float(key['inc'])))*np.max(abs(np.sqrt(b+G*m/r)-q))
    sn = 1e49*next(float(t['stars']) for t in stars if t['ml']==key['ml'])
    mass, rc = float(ref['mass']), float(ref['core_kpc'])
    norm = DARK_FRACTION*mass/burkert(halo_structure(mass,0)[0]/rc)
    def core(r):
        return norm*burkert(r/rc)
    def slope(r):
        x = r/rc
        return norm/rc*4*x*x/((1+x)*(1+x*x))
    assert abs(peak(core(r))-float(ref['core_peak']))<1e-6
    for offset in (None,-.2,0.,.2):
        total = mass if offset is None else mass*10**(offset-float(ref['dm']))
        for dc in (-.1,0.,.1):
            radius, c = halo_structure(total,dc)
            scale = radius/c
            mult = DARK_FRACTION*total/nfw_f(c)
            def cusp(r):
                return mult*nfw_f(r/scale)
            def derivative(r):
                x = r/scale
                return mult/scale*x/(1+x)**2
            initial, final = (cusp,derivative), (core,slope)
            global_work = work(initial,final,radius) if offset is None else ''
            grid = np.geomspace(1e-5,radius,8193)
            diff = cusp(grid)-core(grid)
            assert diff[0]>0
            if offset is None:
                diff[-1] = 0
            cuts = np.flatnonzero(diff[:-1]*diff[1:]<0)
            valid = diff[-1]<=0 and len(cuts)<=1
            join = energy = exact = residual = frac = returned = ''
            if valid:
                join = radius
                if len(cuts):
                    i = cuts[0]
                    join = brentq(lambda x: cusp(x)-core(x),grid[i],grid[i+1])
                    assert slope(join)>=derivative(join)
                energy = work(initial,final,join)
                assert energy>0
                exact = int(join>=r[-1])
                residual = peak(np.minimum(cusp(r),core(r)))
                if exact:
                    assert abs(residual-peak(core(r)))<1e-7
                frac = energy/sn
                returned = frac*.6
            yield dict(**key,assignment='fit' if offset is None else offset,dc=dc,
                       m200=total,c=c,r200=radius,core_kpc=rc,join_kpc=join,
                       preserves_inner=exact,peak_kms=residual,global_erg=global_work,
                       local_erg=energy,sn_erg=sn,fraction=frac,fraction_return40=returned)


base,out = map(Path,sys.argv[1:])
out.mkdir()
data = [d for i in range(6) for d in read(base/f'ddo47_outer_1756508_{i}/products/rings.csv')]
stars = read(base/'ddo47_outer_1756508_0/products/summary.csv')
rows = [row for ref in read(base/'ddo47_separate_1756563/products/summary.csv')
        for row in evaluate(ref,stars,data)]
assert len(rows)==288
write_table(out/'summary.csv',rows)
