"""Check fitted bends from potentials and resolve the omitted angular information."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import roots_legendre
from g480_shot import G,R,W,read,write

def potential(r,knot,amp,pars,l):
    # Split the Green function exactly at the evaluation point.
    m,rv,c = pars
    edge = np.sort(np.r_[knot,r])
    x,w = roots_legendre(12)
    half = np.diff(edge)[:,None]/2
    s = (edge[:-1,None]+half*(1+x)).ravel()
    dm = (half*w).ravel()*m*s/(s+rv/c)**2/(np.log1p(c)-c/(1+c))
    u = np.minimum(r,s)/np.maximum(r,s)
    return -G*1e13*np.sum(dm*np.interp(s,knot,amp)*u**l/np.maximum(r,s))/(2*l+1)

def predict(profile,pars,angles,h):
    knot = np.array([float(z['r_kpc']) for z in profile])
    assert np.all(np.diff(knot)>0)
    x = np.cos(angles)
    out = np.zeros((6,64))
    for l,key,angular in [(1,'a',x),(3,'b',(5*x**3-3*x)/2)]:
        amp = np.array([float(z[key]) for z in profile])
        if not amp.any():
            continue
        def phi(r):
            return potential(r,knot,amp,pars,l)
        for j,r in enumerate(R):
            out[j] += angular*(phi(r-2*h)-8*phi(r-h)+8*phi(r+h)-phi(r+2*h))/(12*h)
    return W@(out-np.roll(out,32,axis=1))

def norm(x):
    return np.sqrt(np.mean(x*x))

def main(root,parent):
    budget = read('provenance/results/ngc1744_centres_1751479/products/budgets.csv')
    a, = [v for v in budget if v['case']=='A']
    pars = [float(a[k]) for k in ('m200','r200','c200')]
    angles = np.arange(64)*np.pi/32
    selected = np.arange(-5,6)%64
    profiles = read(parent/'profiles.csv')
    rows = []
    for fit in read(parent/'fits.csv'):
        if fit['step']!='0.25' or fit['feasible']!='1':
            continue
        key = {k:fit[k] for k in ('model','decline','case','option')}
        p = [v for v in profiles if v['step']=='0.25' and all(v[k]==val for k,val in key.items())]
        opt = key['option']
        src = 'ngc1744_centre_grids_1751504' if opt in ('fine','wide') else 'ngc1744_sky_1751511'
        with np.load(root/src/'products'/opt/key['case']/'fields/fields.npz') as f:
            np.testing.assert_allclose(f['radius_kpc'][-6:],R)
            np.testing.assert_allclose(f['phi_rad'],angles)
            g = (f['resolved_qumond'][0,-6:]-f['resolved_nfw'][0,-6:])*1e13
        target = W@(g-np.roll(g,32,axis=1))
        halo = predict(p,pars,angles,.0005)
        np.testing.assert_allclose(halo,predict(p,pars,angles,.001),atol=2e-6,rtol=0)
        gap = target[:,selected].mean(1)
        np.testing.assert_allclose(gap,[float(fit['gap152']),float(fit['gap168'])],atol=1e-8)
        error = np.max(abs(halo[:,selected].mean(1)-gap))
        assert error<2e-6,error
        basis = np.stack([np.cos(angles),np.sin(angles),np.cos(3*angles),np.sin(3*angles)])
        def residual(arr):
            return arr-(arr@basis.T)@basis/32
        assert norm(residual(halo))<1.e-9
        rows.append(dict(**key,mean_error=error,raw_rms=norm(target),fitted_rms=norm(target-halo),
                         higher_rms=norm(residual(target)),higher_fraction=norm(residual(target))/norm(target),
                         ray_residual=norm((target-halo)[:,selected])))
    write(Path('checks.csv'),rows)
    for group in sorted(set((v['model'],v['decline']) for v in rows)):
        sub = [v for v in rows if (v['model'],v['decline'])==group]
        print(group,len(sub),*(f'{k}={min(v[k] for v in sub):.5g}..{max(v[k] for v in sub):.5g}'
              for k in ('mean_error','raw_rms','fitted_rms','higher_rms','higher_fraction','ray_residual')))

if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
