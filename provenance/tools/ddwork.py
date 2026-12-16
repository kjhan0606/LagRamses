"""Virial energy scale of the fitted DDO 154 halo transformations."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.special import roots_laguerre, roots_legendre
from ngc2403_external_halo import G, DARK_FRACTION, nfw_f, halo_structure


def shells(cfg,gas_height,gas,order):
    source = 'hi' if gas else 'star'
    profile = np.loadtxt(source+'_profile_code.dat',skiprows=1)
    r,d = profile.T
    r = 64*r
    x,w = roots_legendre(order)
    half = np.diff(r)[:,None]/2
    u = r[:-1,None]+half*(1+x)
    mass = 2*np.pi*u*half*w*np.interp(u,r,d)*1e6/cfg['surface_density_to_code_per_msun_pc2']
    if gas:
        lo,hi = 64*cfg['gas_taper_start_code'],64*cfg['gas_taper_end_code']
        mass *= np.clip((hi-u)/(hi-lo),0,1)
    target = cfg['gas_mass_msun_including_helium' if gas else 'stellar_mass_msun']
    np.testing.assert_allclose(mass.sum(),target,rtol=.002)
    z,weights = roots_laguerre(2*order)
    scale = gas_height if gas else 64*cfg['star_exp_scaleheight_code']
    if callable(scale):
        scale = scale(u.ravel()[:,None])
        assert np.isfinite(scale).all() and np.all(scale>0)
    return np.hypot(u.ravel()[:,None],scale*z),mass.ravel()[:,None]*weights


def evaluate(row,cfg,order,*,gas_profile=None):
    m,c,dc,h,rc,n = [float(row[k]) for k in ('mass','c','dc','height','core_kpc','exponent')]
    rv,expected = halo_structure(m,dc)
    np.testing.assert_allclose(c,expected)
    rs = rv/c
    norm = DARK_FRACTION*m/nfw_f(c)
    def cusp(r):
        return norm*nfw_f(r/rs)
    def factor(r):
        return (np.tanh(r/rc)/np.tanh(rv/rc))**n
    def delta(r):
        return cusp(r)*(1-factor(r))
    def integrand(r):
        x = r/rs
        a = cusp(r)
        da = norm*x/(rs*(1+x)**2)
        f = factor(r)
        df = n*f*(1-np.tanh(r/rc)**2)/(rc*np.tanh(r/rc))
        return a*(da-f*(f*da+a*df))/r
    # Equal enclosed mass at R200 cancels the outer boundary term.
    raw = quad(integrand,0,rv,epsrel=1e-10)[0]
    r = np.geomspace(1e-8,rv,order*4096+1)
    diff = delta(r)
    direct = cumulative_trapezoid(diff*cusp(r)*(1+factor(r))/r**2,r)[-1]/2
    np.testing.assert_allclose(raw,direct,rtol=1e-6)
    tail = -cumulative_trapezoid((diff/r**2)[::-1],r[::-1],initial=0)[::-1]
    unit = .5*G*1.98847e43
    contributions = [raw*unit]
    for gas in (False,True):
        radius,dm = shells(cfg,h if gas_profile is None else gas_profile,gas,order)
        # A baryon shell exterior to the truncated halo contributes zero.
        s = np.minimum(radius,rv)
        extra = np.interp(s,r,tail)+delta(s)/s
        contributions.append(unit*np.sum(dm*extra))
    assert min(contributions)>0 and delta(rv)==0
    return np.array(contributions)


def run():
    cfg = json.loads(Path('source_contract.json').read_text())
    with open('fits.csv') as f:
        rows = [r for r in csv.DictReader(f) if int(r['limit'])>0]
    assert len(rows)==8
    budget = 1e49*cfg['stellar_mass_msun']
    with open('summary.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('height anchor limit core_kpc self_erg stellar_erg gas_erg total_erg reference_erg ratio ratio_return40 max_component_change'.split())
        for row in rows:
            a,b = [evaluate(row,cfg,k) for k in (16,32)]
            err = np.max(abs(a/b-1))
            assert err<1e-3
            ratio = b.sum()/budget
            out.writerow([row[k] for k in ('height','anchor','limit','core_kpc')]+
                         [*b,b.sum(),budget,ratio,.6*ratio,err])


if __name__=='__main__':
    run()
