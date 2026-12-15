"""Measure the l=2, m=2 midplane acceleration from individual halo particles."""
import csv
import sys
from pathlib import Path
import numpy as np
from ngc2403_external_halo import G


def kernel(r,R):
    """Per unit G*mass and per unit density harmonic, radius in kpc."""
    s = np.asarray(r)[None,:]
    x = np.asarray(R)[:,None]
    inside = s<=x
    a = np.minimum(s,x)**2/np.maximum(s,x)**3/(5*x)
    return np.vstack((np.where(inside,-3,2)*a,2j*a))


def field(xyz,m,R):
    """Proper kpc, solar masses, disc frame. Output (km/s)^2/kpc."""
    xyz = np.asarray(xyz,float)
    m = np.broadcast_to(np.asarray(m,float),(len(xyz),))
    R = np.asarray(R,float)
    if xyz.shape!=(len(xyz),3) or not np.isfinite(xyz).all() or not np.all(np.isfinite(m)&(m>0)):
        raise ValueError('Invalid particle array')
    if R.ndim!=1 or len(R)==0 or not np.all(np.isfinite(R)&(R>0)):
        raise ValueError('Invalid ring radii')
    # Split into radial intervals once. Sum interior and exterior moments.
    inside = np.zeros(len(R)+1,complex)
    outside = np.zeros_like(inside)
    order = R.argsort()
    radii = R[order]
    for start in range(0,len(m),65536):
        sl = slice(start,start+65536)
        x,y,z = xyz[sl].T
        r = np.sqrt(x*x+y*y+z*z)
        ix = radii.searchsorted(r,side='left')
        b = .75*G*m[sl]*(x-1j*y)**2
        for arr,v in [(inside,b),(outside,np.divide(b,r**5,out=np.zeros_like(b),where=r>0))]:
            arr += (np.bincount(ix,v.real,minlength=len(arr))+
                    1j*np.bincount(ix,v.imag,minlength=len(arr)))
    i = np.cumsum(inside)[:-1]/radii**4
    o = np.cumsum(outside[::-1])[::-1][1:]*radii
    return np.array([-3*i+2*o,2j*(i+o)])[:,order.argsort()]


def check():
    # Independent projection of the degree-two Legendre term for point masses.
    R = np.array([2.,.5,1.])
    t = np.arange(32)*np.pi/16
    direction = np.array([np.cos(t),np.sin(t),np.zeros_like(t)])
    tangent = np.array([-np.sin(t),np.cos(t),np.zeros_like(t)])
    xyz = np.array([[.3,-.5,.2],[1.,.4,.8],[-3.,.2,1.],[.3,0.,0.]])
    m = np.arange(1,5)*1.e7
    ref = np.zeros((2,len(R),len(t)))
    for a,point in zip(m,xyz):
        s = np.linalg.norm(point)
        u,v = point@direction/s,point@tangent/s
        for k,x in enumerate(R):
            scale = G*a*min(x,s)**2/max(x,s)**3/x
            ref[0,k] += scale*(-3 if s<x else 2)*(3*u*u-1)/2
            ref[1,k] += scale*3*u*v
    observed = field(xyz,m,R)
    np.testing.assert_allclose(observed,2*(ref*np.exp(-2j*t)).mean(-1),atol=1e-11)
    np.testing.assert_allclose(field(np.vstack((xyz,[0,0,0])),np.r_[m,1.e12],R),observed)


def main(base,prior,out):
    from ddo133_particles import draw
    from ddo133_quadrupole import A,KPC,modes,basis,fit
    check()
    with prior.open() as f:
        counts = list(csv.DictReader(f))
    rng = np.random.default_rng(1757052)
    r = A*KPC
    sel = np.isin(A,np.arange(110,166,11))
    R = r[sel]
    rows,profiles = [],[]
    for view,task in ((0,5),(9,7)):
        with np.load(base/f'ddo133_mass_1753409_{task}/products/planes.npz') as f:
            (g,N),(q,F) = [modes(f[f'extended_robust_fine_{m}_plane']) for m in ('g','q')]
        mass = np.diff(np.r_[0,(q-g)*r*r/G])
        B = basis(r,mass*G/np.diff(np.r_[0,r**3]),4)
        target = F[2]-N[2]
        coeff = fit(B,target)
        truth = B[:,sel]@coeff
        residual = target[:,sel]-truth
        for level in (12,13):
            sub = [v for v in counts if int(v['view'])==view and int(v['level'])==level]
            mp = float(sub[0]['mp'])
            W = B[:,sel].reshape(-1,4)
            prior_error = np.linalg.norm(W*np.array([float(v['analytic_rms']) for v in sub]))
            trials = np.zeros((64,2,6),complex)
            variance = np.zeros((12,12),complex)
            core = np.zeros_like(variance)
            parts = [np.array([0])]+list(np.array_split(np.arange(1,len(r)),4))
            for zone,ids in enumerate(parts):
                c = 0j if zone==0 else coeff[zone-1]
                M = mass[ids].sum()
                lo,hi = np.r_[0,r][ids],r[ids]
                # Gaussian quadrature in radius, split at each density and force knot.
                x,w = np.polynomial.legendre.leggauss(12)
                s = lo[:,None]+(hi-lo)[:,None]*(1+x)/2
                p = (mass[ids]/M)[:,None]*1.5*w*s**2/(hi**2+hi*lo+lo**2)[:,None]
                np.testing.assert_allclose(p.sum(),1)
                K = kernel(s.ravel(),R)
                if zone:
                    np.testing.assert_allclose(G*M*(K@p.ravel()),W[:,zone-1],atol=1e-9)
                # Compound Poisson counts include monopole sampling fluctuations.
                cov = G**2*mp*M*7.5*(K*p.ravel())@K.conj().T
                variance += cov
                if not zone:
                    core = cov
                cdf = mass[ids].cumsum()/M
                cdf[-1] = 1.
                for trial in trials:
                    n = rng.poisson(M/mp)
                    j = cdf.searchsorted(rng.random(n))
                    radius = np.cbrt(lo[j]**3+rng.random(n)*(hi[j]**3-lo[j]**3))
                    trial += field(draw(rng,n,c)*radius[:,None],mp,R)
            noise = np.sqrt(np.trace(variance).real)
            error = trials-truth
            rms = np.sqrt(np.sum(abs(error)**2)/len(trials))
            assert .7<rms/noise<1.3
            assert np.linalg.norm(error.mean(0))<4*noise/np.sqrt(len(trials))
            np.testing.assert_allclose(variance,variance.conj().T,atol=1e-10)
            assert np.linalg.eigvalsh(variance).min()>-1e-9
            std = np.sqrt(variance.diagonal().real)
            corr = variance/std[:,None]/std
            np.testing.assert_allclose(truth,B[:,sel]@coeff)
            record = dict(view=view,level=level,ratio_to_zone=noise/prior_error,
                          over_halo=noise/np.linalg.norm(truth),over_residual=noise/np.linalg.norm(residual),
                          over_total=noise/np.linalg.norm(q[sel]),core_share=np.trace(core).real/noise**2,
                          simulation_ratio=rms/noise,radial_corr=np.diag(corr[:6,:6],1).real.mean(),
                          tangent_corr=np.diag(corr[6:,6:],1).real.mean())
            print(view,level,*[round(v,5) for v in list(record.values())[2:]],flush=True)
            rows.append(record)
            for i,j in np.ndindex(12,12):
                profiles.append(dict(view=view,level=level,i=i,j=j,real=variance[i,j].real,imag=variance[i,j].imag))
    out.mkdir()
    for name,data in [('summary',rows),('covariance',profiles)]:
        with (out/(name+'.csv')).open('x') as f:
            w = csv.DictWriter(f,fieldnames=data[0],lineterminator='\n')
            w.writeheader()
            w.writerows(data)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
