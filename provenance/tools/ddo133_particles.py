"""Particle measurement of a halo density quadrupole relative to a fixed disc."""
from pathlib import Path
import csv
import sys
import numpy as np


def estimate(xyz,mass,edges):
    """Centred proper kpc in disc coordinates, shell convention (lo,hi]."""
    xyz = np.asarray(xyz,float)
    mass = np.broadcast_to(np.asarray(mass,float),(len(xyz),))
    if xyz.shape!=(len(xyz),3) or not np.isfinite(xyz).all() or not np.all(np.isfinite(mass)&(mass>0)):
        raise ValueError('Invalid particles')
    if edges[0]<0 or not np.all(np.diff(edges)>0):
        raise ValueError('Invalid shell bounds')
    r = np.linalg.norm(xyz,axis=1)
    shell = np.searchsorted(edges,r,side='left')-1
    result = []
    for j in range(len(edges)-1):
        ok = shell==j
        if not ok.any():
            raise ValueError('Empty shell')
        w = mass[ok]/mass[ok].sum()
        x,y,_ = xyz[ok].T/r[ok]
        value = 3.75*(x-1j*y)**2
        c = w@value
        result.append((c,1/(w@w)))
    return result


def draw(rng,n,c):
    """Exact angular rejection sampler. Radial PDF is irrelevant within one zone."""
    m = int(n*(1+abs(c))*1.15+100)
    z = rng.uniform(-1,1,m)
    p = rng.uniform(0,2*np.pi,m)
    xy = np.sqrt(1-z*z)*np.exp(1j*p)
    use = rng.uniform(0,1+abs(c),m)<1+(c*xy**2).real
    if use.sum()<n:
        return draw(rng,n,c)
    return np.stack([xy.real,xy.imag,z],axis=1)[use][:n]


def main(src,out):
    from ddo133_quadrupole import A,KPC,modes,basis,fit
    from ngc2403_external_halo import G
    root = Path(__file__).resolve().parents[1]
    def read(file):
        with (root/file).open() as f:
            return list(csv.DictReader(f))
    prior = read('results/ddo133_quadnoise_1754679/products/fits.csv')
    masses = read('results/ddo133_parent_screen_1755010/products/scenarios.csv')
    target, = [a for a in masses if a['light']=='extended' and float(a['ml'])==.3
               and float(a['ds'])==float(a['dc'])==0]
    def param(k):
        return float(next(x.split('=')[1] for x in (root/'tools/rar_dwarf_mpi.nml').read_text().splitlines()
                          if x.strip().startswith(k+'=')))
    frac = 1-param('omega_b')/param('omega_m')
    mp12 = frac*float(target['m200c_msun'])/float(target['n12'])
    np.testing.assert_allclose(float(target['n13']),8*float(target['n12']))
    rng = np.random.default_rng(1754679)
    rows = []
    # Independent tests of radial bin membership, weights and rotation convention.
    a,b = estimate([[1,0,0],[0,1,0],[0,0,2],[0,0,0]],[3,1,1,2],[0,1,2])
    np.testing.assert_allclose([*a,*b],[1.875,1.6,0,1])
    xyz = draw(rng,5000,.2+.15j)
    u = xyz[:,0]+1j*xyz[:,1]
    rot = u*np.exp(.41j)
    def single(points):
        return estimate(points,1.,[0,2])[0][0]
    np.testing.assert_allclose(single(np.c_[rot.real,rot.imag,xyz[:,2]]),single(xyz)*np.exp(-.82j))
    r = A*KPC
    for view,task in ((0,5),(9,7)):
        with np.load(src/f'ddo133_mass_1753409_{task}/products/planes.npz') as f:
            assert str(f['origin'])==('p3' if view==0 else 'iorio') and f['pa']==20 and f['ml']==.3
            (g,N),(q,F) = [modes(f[f'extended_robust_fine_{m}_plane']) for m in ('g','q')]
        enclosed = (q-g)*r*r/G
        mass = np.diff(np.r_[0,enclosed])
        assert mass.min()>0
        density = mass*G/np.diff(np.r_[0,r**3])
        coeff = fit(basis(r,density,4),F[2]-N[2])
        for zone,ids in enumerate(np.array_split(np.arange(1,len(A)),4)):
            row, = [a for a in prior if int(a['view'])==view and int(a['zones'])==4 and int(a['zone'])==zone]
            c = complex(float(row['real']),float(row['imag']))
            np.testing.assert_allclose(c,coeff[zone],atol=1e-9,rtol=0)
            lo,hi = r[ids[0]-1],r[ids[-1]]
            m = mass[ids].sum()
            for level,mp in ((12,mp12),(13,mp12/8)):
                n = round(m/mp)
                samples = []
                for _ in range(128):
                    pos = draw(rng,n,c)*((lo+hi)/2)
                    val,neff = estimate(pos,mp,[lo,hi])[0]
                    np.testing.assert_allclose(neff,n,rtol=1e-10)
                    samples.append(val)
                samples = np.array(samples)
                rms = np.sqrt(np.mean(abs(samples-c)**2))
                theory = np.sqrt((7.5-abs(c)**2)/n)
                assert .7<rms/theory<1.3 and abs(samples.mean()-c)<4*theory/np.sqrt(len(samples))
                angle = abs(np.angle(samples/c,deg=True))/2
                d = dict(view=view,zone=zone,level=level,lo=lo,hi=hi,msun=m,mp=mp,n=n,
                         contrast=abs(c),analytic_rms=theory,measured_rms=rms,
                         relative=theory/abs(c),angle90=np.percentile(angle,90),
                         n_for_10pct=int(np.ceil((7.5-abs(c)**2)/(.1*abs(c))**2)))
                rows.append(d)
                print(view,zone,level,n,*[round(d[k],4) for k in ('contrast','relative','angle90')],d['n_for_10pct'],flush=True)
    out.mkdir()
    with (out/'resolution.csv').open('x') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
