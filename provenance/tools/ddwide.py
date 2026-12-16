"""DDO 154 nested halo ranges on frozen synthetic fields, without velocity data."""
import csv
from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from ddwork import evaluate
from ngc2403_external_halo import halo_parameters, halo_structure, forward_stellar_mass, dm_v2


def read(name):
    with open(name+'.csv') as f:
        return [x for x in csv.DictReader(f) if x['limit']=='4']


def rms(x):
    return np.sqrt(np.mean(x*x))


def scan(ref,points,cfg,summary,details):
    tag = ref['anchor']
    h,ms = float(ref['height']),float(ref['mstar'])
    r,b,q,control = np.array([[float(p[k]) for k in
        ('radius_kpc','baryon_kms','qumond_kms','halo_plus_disc_kms')] for p in points]).T
    np.testing.assert_allclose(r,4040*np.pi/648000*np.arange(60,391,30),rtol=1e-13)
    def speeds(x):
        m = 10**x[0]
        rv,c = halo_structure(m,x[1])
        f = (np.tanh(r/x[3])/np.tanh(rv/x[3]))**x[2]
        v2 = dm_v2(r,m,rv,c)*f
        assert np.all(np.diff(r*v2)>0)
        return np.sqrt(b*b+v2)
    def residual(x):
        return 2*np.log10(speeds(x)[2:9]/q[2:9])
    solutions = {}
    for flags in product((0,1),repeat=3):
        a,d,t = flags
        width,dc,rc = (.15,.30)[a],(.11,.22)[d],(4.55,9.1)[t]
        lo,hi = [[np.log10(halo_parameters(ms,-j*width,0)[0]),j*dc,
                  (j+1)/2,1.1375 if j<0 else rc] for j in (-1,1)]
        rng = np.random.default_rng(1763220)
        nested = [z for key,z in solutions.items() if all(i<=j for i,j in zip(key,flags))]
        starts = [np.mean([lo,hi],axis=0),*rng.uniform(lo,hi,(7,4)),*(z.x for z in nested)]
        trials = [least_squares(residual,x,bounds=(lo,hi),gtol=1e-12,ftol=1e-12,
                               xtol=1e-12,max_nfev=1000) for x in starts]
        z = min((z for z in trials if z.success),key=lambda z:z.cost)
        assert all(z.cost<=p.cost+1e-10 for p in nested)
        solutions[flags] = z
        m,delta,n,core = z.x
        mass = 10**m
        rv,c = halo_structure(mass,delta)
        offset = np.log10(ms/forward_stellar_mass(mass))
        assert abs(offset)<=width+1e-8 and core<rv and 0<n<=1
        fit = dict(mass=mass,c=c,dc=delta,height=h,core_kpc=core,exponent=n)
        low,high = [evaluate(fit,cfg,k) for k in (16,32)]
        np.testing.assert_allclose(low,high,rtol=.001)
        high[1] *= ms/cfg['stellar_mass_msun']
        fraction = high.sum()*.6/(1e49*ms)
        v = speeds(z.x)
        diff = v-q
        if not any(flags):
            np.testing.assert_allclose(v,control,atol=1e-5,rtol=0)
            np.testing.assert_allclose(fraction,float(ref['ratio_return40']),rtol=1e-5)
        case = ''.join(k for i,k in zip(flags,'MCR') if i) or 'base'
        prefix = [h,tag,case]
        summary.writerow(prefix+[width,dc,rc,mass,c,offset,delta,n,core,rms(z.fun),
            rms(diff[2:9]),rms(diff[[0,1,9,10,11]]),rms(diff[:2]),rms(diff[9:]),fraction,
            sum(p.success and abs(p.cost-z.cost)<1e-9 for p in trials),len(trials)])
        for i in range(len(r)):
            details.writerow(prefix+[r[i],q[i],v[i],diff[i]])


def main():
    cfg = json.loads(Path('source_contract.json').read_text())
    refs,curves = read('fits'),read('curves')
    assert len({(x['height'],x['anchor']) for x in refs})==len(refs)==6
    with open('scan.csv','w') as f,open('residuals.csv','w') as g:
        a,b = [csv.writer(x,lineterminator='\n') for x in (f,g)]
        a.writerow('height anchor case stellar_width dc_width rc_max mass c offset dc exponent core_kpc rms_dex rms_kms other_kms inner_kms outer_kms ratio_return40 near_best starts'.split())
        b.writerow('height anchor case radius_kpc qumond_kms model_kms difference_kms'.split())
        for ref in refs:
            points = [x for x in curves if all(x[k]==ref[k] for k in ('height','anchor'))]
            scan(ref,points,cfg,a,b)


if __name__=='__main__':
    main()
