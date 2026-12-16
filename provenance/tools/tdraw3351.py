"""Finite aperture and independent particle checks of the odd force noise."""
import numpy as np
from scipy.special import roots_legendre,eval_legendre
import tkernel3351 as force
from tkernel3351 import (root,read_csv,write_csv,Path,ell,G,DARK_FRACTION,M_PER_KPC,
                         halo_structure,nfw_f,rings,budgets,limits)

rng = np.random.default_rng(1764419)
table = read_csv(root/'tkernel3351_1764419'/'sampling.csv')
rows, checks = [], []
n,draws = 2048,1024
units = G*1e16/M_PER_KPC
for ml in (.5,.7):
    rr = [v for v in rings if float(v['ml'])==ml and v['kind']=='none']
    r = force.r = np.array([float(v['kpc']) for v in rr])
    m,c = float(rr[0]['m200']),float(rr[0]['c'])
    rs = force.rs = halo_structure(m,0.)[0]/c
    norm = force.massnorm = DARK_FRACTION*m/nfw_f(c)
    n12 = float(next(v['n'] for v in budgets if float(v['ml'])==ml and
                     v['level']=='12' and v['shell']=='0'))
    mp = norm*np.diff(nfw_f(r[:2]/rs))[0]/n12/8
    total = force.continuum(0.,96)[1]
    x,w = roots_legendre(128)
    for cut in (1.,1.5,2.,4.):
        R = cut*r[-1]
        s = 2*R/(1+x)
        mass = norm*(2*R*w/(1+x)**2)*s/(s+rs)**2
        missing = (force.kernel(s)**2@mass)/(2*ell[:,None]+1)*units**2
        np.testing.assert_allclose(missing[0],0,atol=1e-32)
        finite = total-missing
        assert finite.min()>0
        for l in limits:
            v = ell<=l
            pred = np.sqrt(mp*total[v].sum()/2)
            ref, = [a for a in table if float(a['ml'])==ml and a['kind']=='broad' and
                    int(a['l'])==l and int(a['level'])==13]
            np.testing.assert_allclose(pred,float(ref['noise']),rtol=1e-10)
            rows.append(dict(ml=ml,cut=cut,l=l,radius=R,variance_missing=missing[v].sum()/total[v].sum(),
                             expected_count=norm*nfw_f(R/rs)/mp))
    # The last aperture is four outer radii. Each draw uses one ray, because
    # isotropic sampling gives identical ensemble power at every azimuth.
    sample_mass = norm*nfw_f(R/rs)/n
    per = []
    for i in range(draws):
        target = rng.random(n)*nfw_f(R/rs)
        a = np.sqrt(2*target)
        for _ in range(7):
            a -= (nfw_f(a)-target)*(1+a)**2/a
        np.testing.assert_allclose(nfw_f(a),target,rtol=1.e-9,atol=1.e-14)
        s = a*rs
        u = rng.uniform(-1.,1.,n)
        ray = np.einsum('lrs,ls->lr',force.kernel(s),eval_legendre(ell[:,None],u))
        ray *= units*sample_mass
        if i==0:
            az = rng.uniform(0,2*np.pi,n)
            z = np.sqrt(1-u*u)
            xyz = s[:,None]*np.stack([u,z*np.cos(az),z*np.sin(az)],axis=1)
            np.testing.assert_allclose(force.particles(xyz,np.full(n,sample_mass))[:,:,0],ray,atol=1e-11)
        per.append(np.mean(ray.cumsum(axis=0)**2,axis=1))
    for l in limits:
        power = np.array(per)[:,(l-1)//2]
        expected = sample_mass*finite[ell<=l].sum()/2
        se = power.std(ddof=1)/np.sqrt(draws)
        score = (power.mean()-expected)/se
        assert abs(score)<5
        checks.append(dict(ml=ml,l=l,n=n,draws=draws,mass=sample_mass,expected=np.sqrt(expected),
                           measured=np.sqrt(power.mean()),ratio=np.sqrt(power.mean()/expected),power_z=score))
write_csv(Path('apertures.csv'),rows)
write_csv(Path('draws.csv'),checks)
