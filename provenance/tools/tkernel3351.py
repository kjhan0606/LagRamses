"""Direct odd multipole forces with no density envelope, NGC 3351 null test."""
import numpy as np
from scipy.special import roots_legendre,eval_legendre
from tcap3351 import (root,read_csv,write_csv,Path,T,rms,phi,halo_structure,nfw_f,
                      dm_v2,G,DARK_FRACTION,M_PER_KPC)

ell = np.arange(1,26,2)
rings = read_csv(root/'tfield3351_1764227'/'rings.csv')
anchors = read_csv(root/'tshift3351_1764409'/'offsets.csv')
budgets = read_csv(root/'tparent3351_1764368'/'budget.csv')
sims = read_csv(root/'tshot3351_1764374'/'noise.csv')
angular = eval_legendre(ell[:,None],np.cos(phi))
limits = (1,3,5,9,15,25)
rows,stats = [],[]


def kernel(s):
    # Inward acceleration per G*mass for every degree, radius and particle.
    R = r[None,:,None]
    j = ell[:,None,None]
    ratio = np.minimum(s,R)/np.maximum(s,R)
    radial = np.where(s<R,j+1,-j*ratio)*ratio**j/R**2
    return T@radial


def particles(xyz,mass):
    s = np.linalg.norm(xyz,axis=1)
    assert s.min()>0 and np.all(mass>0) and np.isfinite(xyz).all()
    out = np.zeros((len(ell),2,len(phi)))
    for i in range(0,len(s),512):
        b = slice(i,i+512)
        direction = xyz[b,:2]/s[b,None]
        cosine = direction@np.stack([np.cos(phi),np.sin(phi)])
        coeff = kernel(s[b])*mass[b]
        for k,l in enumerate(ell):
            out[k] += coeff[k]@eval_legendre(l,cosine)
    return out*G*1e16/M_PER_KPC


def continuum(d,n):
    # Separate at all force jumps and at the displaced cusp. The last
    # interval maps [r3,infinity) onto a finite inverse-radius interval.
    t,w = roots_legendre(n)
    middle = [0.,d,*r] if d else [0.,*r]
    fields = np.zeros((len(ell),2))
    var = np.zeros_like(fields)
    for i,a in enumerate(middle[1:]):
        lo = middle[i]
        s = (a+lo+(a-lo)*t)/2
        ds = (a-lo)*w/2
        if a==r[-1]:
            s = np.r_[s,2*a/(1+t)]
            ds = np.r_[ds,2*a*w/(1+t)**2]
        K = kernel(s)
        mass0 = massnorm*ds*s/(s+rs)**2
        var += (K**2@mass0)/(2*ell[:,None]+1)
        if d:
            # u = cos(angle to translation). Integrate instead in distance
            # to the displaced centre to cancel the NFW cusp analytically.
            big,small = np.maximum(s,d)[:,None],np.minimum(s,d)[:,None]
            dist = big+small*t
            u = .5*small/big*(1-t*t)-t
            weight = massnorm*ds[:,None]*s[:,None]**2*w/(2*big*(rs+dist)**2)
            for k,l in enumerate(ell):
                fields[k] += K[k]@(weight*eval_legendre(l,u)).sum(axis=1)
    units = G*1e16/M_PER_KPC
    return fields[:,:,None]*angular[:,None,:]*units,var*units**2


if __name__=='__main__':
    for ml in (.5,.7):
        rr = [v for v in rings if float(v['ml'])==ml and v['kind']=='none']
        r = np.array([float(v['kpc']) for v in rr])
        m,c = float(rr[0]['m200']),float(rr[0]['c'])
        r200,cc = halo_structure(m,0.)
        rs = r200/c
        massnorm = DARK_FRACTION*m/nfw_f(c)
        n12 = float(next(v['n'] for v in budgets if float(v['ml'])==ml and
                         v['level']=='12' and v['shell']=='0'))
        mp = massnorm*np.diff(nfw_f(r[:2]/rs))[0]/n12
        xyz = np.array([[.12,.05,.2],[.25,-.31,.1],[15.,-12.,3.],[9.,11.,-3.]])
        masses = np.arange(1.,5.)*1e9
        exact = np.zeros((3,360))
        for (x,y,z),mass in zip(xyz,masses):
            u = x*np.cos(phi)+y*np.sin(phi)
            dist = np.sqrt(r[:,None]**2+x*x+y*y+z*z-2*r[:,None]*u)
            exact += G*mass*1e16/M_PER_KPC*(r[:,None]-u)/dist**3
        point = particles(xyz,masses)
        np.testing.assert_allclose(point.sum(axis=0),T@(.5*(exact-np.roll(exact,180,axis=1))),atol=2e-9)
        np.testing.assert_allclose(particles(-xyz,masses),-point,atol=1e-12)
        for v in anchors:
            if float(v['ml'])!=ml:
                continue
            d = float(v['kpc'])
            dist = np.hypot(r[:,None]-d*np.cos(phi),d*np.sin(phi))
            g = dm_v2(dist,m,r200,c)*(r[:,None]-d*np.cos(phi))/dist**2*1e16/M_PER_KPC
            ref = T@(.5*(g-np.roll(g,180,axis=1)))
            np.testing.assert_allclose(rms(ref),float(v['direct']),atol=1e-12)
            f,var = continuum(d,64)
            f2,var2 = continuum(d,96)
            np.testing.assert_allclose(f,f2,atol=1e-11)
            np.testing.assert_allclose(var,var2,rtol=1e-8)
            assert rms(f.sum(axis=0)-ref)<1.e-10
            for l in limits:
                bias = rms(f[ell<=l].sum(axis=0)-ref)
                rows.append(dict(ml=ml,d=d,l=l,exact=rms(ref),truncation=bias,legacy=float(v['bias'])))
        for z in sims:
            if float(z['ml'])!=ml:
                continue
            level = int(z['level'])
            delta = np.load(root/'tfield3351_1764227'/'forces.npz')[f"{z['kind']}_{ml}"]
            y = delta[1]-delta[2]
            target = T@(.5*(y-np.roll(y,180,axis=1)))
            np.testing.assert_allclose(rms(target),float(z['signal']))
            for l in limits:
                noise = np.sqrt(mp*8.**(12-level)*var[ell<=l].sum()/2)
                sub = np.fft.rfft(target)
                sub[:,l+1:] = 0
                signal = rms(np.fft.irfft(sub))
                stats.append(dict(ml=ml,kind=z['kind'],level=level,l=l,noise=noise,
                                  angular_signal=signal,noise_over_band=noise/signal,
                                  retained_power=(signal/rms(target))**2,noise_over_full=noise/rms(target)))
    assert (len(rows),len(stats))==(108,96)
    write_csv(Path('accuracy.csv'),rows)
    write_csv(Path('sampling.csv'),stats)
