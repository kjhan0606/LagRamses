"""Fit DDO 154 synthetic fields subject to a ceiling on halo rearrangement work."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from ddwork import evaluate, shells
from ngc2403_external_halo import (halo_parameters, halo_structure, forward_stellar_mass,
                                  dm_v2, DARK_FRACTION, nfw_f, G)


def read(name):
    with open(name+'.csv') as f:
        return list(csv.DictReader(f))


def fast_work(cfg,h,ms):
    # Deposit external shell masses on a fixed radial grid. Interchanging the
    # order of the two radial integrals gives the cumulative mass term.
    r = np.geomspace(1e-6,100.,4097)
    dm = np.zeros_like(r)
    for gas in (False,True):
        u,w = shells(cfg,h,gas,16)
        if not gas:
            w *= ms/cfg['stellar_mass_msun']
        i = np.searchsorted(r,u)
        assert i.min()>0 and i.max()<len(r)
        t = (u-r[i-1])/(r[i]-r[i-1])
        np.add.at(dm,i,w*t)
        np.add.at(dm,i-1,w*(1-t))
    enclosed = np.cumsum(dm)
    dr = np.diff(r)
    weight = (np.r_[0,dr]+np.r_[dr,0])/(2*r*r)
    ext = dm/r+(enclosed-.5*dm)*weight

    def ratio(x):
        logm,dc,n,rc = x
        mass = 10**logm
        rv,c = halo_structure(mass,dc)
        assert rv<r[-1]
        cusp = DARK_FRACTION*mass*nfw_f(r*c/rv)/nfw_f(c)
        f = np.minimum(np.tanh(r/rc)/np.tanh(rv/rc),1.)**n
        diff = cusp*(1-f)
        integrand = diff*(ext+.5*cusp*(1+f)*weight)
        return integrand.sum()*.5*G*1.98847e43*.6/(ms*1e49)
    return ratio


def run(ref,cfg,summary,detail):
    h,tag,ms = float(ref['height']),ref['anchor'],float(ref['mstar'])
    def same(row):
        return row['anchor']==tag and float(row['height'])==h
    points = [row for row in read('curves') if same(row) and row['limit']=='4']
    r,b,q = np.array([[float(row[k]) for k in ('radius_kpc','baryon_kms','qumond_kms')]
                      for row in points]).T
    old = {row['case']:row for row in read('scan') if same(row)}
    optimize(h,tag,ms,cfg,r,b,q,old,summary,detail)


def optimize(h,tag,ms,cfg,r,b,q,old,summary,detail,*,profile=None):
    """With a new vertical profile, use the prior solutions only as starts."""
    assert len(r)==12 and np.all(np.diff(r)>0)
    lo,hi = [[np.log10(halo_parameters(ms,-i*.3,0)[0]),i*.22,(i+1)/2,rc]
             for i,rc in [(-1,1.1375),(1,9.1)]]
    bounds = list(zip(lo,hi))
    energy = fast_work(cfg,h if profile is None else profile,ms)
    def speeds(x):
        m = 10**x[0]
        rv,c = halo_structure(m,x[1])
        f = (np.tanh(r/x[3])/np.tanh(rv/x[3]))**x[2]
        return np.sqrt(b*b+dm_v2(r,m,rv,c)*f)
    def loss(x):
        return np.mean((20*np.log10(speeds(x)[2:9]/q[2:9]))**2)
    def vector(row):
        return np.array([np.log10(float(row['mass'])),float(row['dc']),
                         float(row['exponent']),float(row['core_kpc'])])
    for row in (old.values() if profile is None else ()):
        x = vector(row)
        np.testing.assert_allclose(energy(x),float(row['ratio_return40']),rtol=2e-4)
        np.testing.assert_allclose(loss(x),100*float(row['rms_dex'])**2,rtol=1e-10)
    starts = [vector(old[k]) for k in ('base','MCR')]
    starts.extend(np.random.default_rng(1763231).uniform(lo,hi,(6,4)))
    last = np.inf
    for cap in (.01,.03,.05,.10,.20):
        # Leave a numerical margin for the independent fine quadrature.
        constraint = dict(type='ineq',fun=lambda x: .9997-energy(x)/cap)
        trials = [minimize(loss,x,method='SLSQP',bounds=bounds,constraints=constraint,
                           options=dict(ftol=1e-11,maxiter=300)) for x in starts]
        good = [p for p in trials if p.success and constraint['fun'](p.x)>=-1e-8]
        best = min(good,key=lambda p:p.fun)
        x = best.x
        assert best.fun<=last+1e-8 and len(good)>=2
        last = best.fun
        starts = starts[:8]+[x]
        mass = 10**x[0]
        rv,c = halo_structure(mass,x[1])
        row = dict(mass=mass,c=c,dc=x[1],height=h,core_kpc=x[3],exponent=x[2])
        work = evaluate(row,cfg,32,gas_profile=profile)
        work[1] *= ms/cfg['stellar_mass_msun']
        actual = work.sum()*.6/(ms*1e49)
        np.testing.assert_allclose(energy(x),actual,rtol=2e-4)
        assert 0<actual<=cap
        if cap==.20 and profile is None:
            np.testing.assert_allclose(best.fun,100*float(old['MCR']['rms_dex'])**2,atol=1e-8)
        v = speeds(x)
        dv = v-q
        rms = lambda a: np.sqrt(np.mean(a*a))
        near = sum(p.fun-best.fun<1e-7 for p in good)
        summary.writerow([h,tag,cap,actual,energy(x),mass,c,np.log10(ms/forward_stellar_mass(mass)),
                          *x[1:],np.sqrt(best.fun)/10,rms(dv[2:9]),rms(dv[:2]),rms(dv[9:]),
                          near,len(good),len(trials)])
        for a,y,z in zip(r,q,v,strict=True):
            detail.writerow([h,tag,cap,a,y,z,z-y])
        print(h,tag,cap,actual,near,flush=True)


if __name__=='__main__':
    cfg = json.loads(Path('source_contract.json').read_text())
    refs = [x for x in read('fits') if x['limit']=='4']
    assert len(refs)==6
    with open('caps.csv','w') as f,open('residuals.csv','w') as g:
        a,b = [csv.writer(x,lineterminator='\n') for x in (f,g)]
        a.writerow('height anchor cap fraction fast_fraction mass c offset dc exponent core_kpc rms_dex rms_kms inner_kms outer_kms near_best success starts'.split())
        b.writerow('height anchor cap radius_kpc qumond_kms model_kms difference_kms'.split())
        for ref in refs:
            run(ref,cfg,a,b)
