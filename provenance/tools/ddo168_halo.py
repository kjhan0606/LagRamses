"""Find explicit common NFW alternatives without fitting measured speeds."""
import sys
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from ngc2403_external_halo import halo_parameters, dm_v2, write_table

root,out = map(Path,sys.argv[1:])
out.mkdir()
def read(folder, file):
    with (root/folder/'products'/file).open() as f:
        return list(csv.DictReader(f))

ref = 'ddo168_refine_1755712'
proj = 'ddo168_projection_1755770'
speeds = read(proj,'speeds.csv')
curves = read(ref,'curves.csv')
bends = read(ref,'bends.csv')
forecasts = read(proj,'forecast.csv')
r = np.array([1.24,2.06,2.89])
results = []
for inc in ('46.5','63.0'):
    cases = []
    for name in ('NA','R'):
        def pick(rows):
            return [a for a in rows if a['map']==name and a['inc']==inc and
                    (a.get('case')=='32_512' or a.get('cells')=='512')]
        b, = pick(bends)
        obs = pick(speeds)
        data = pick(curves)
        np.testing.assert_array_equal([float(d['r']) for d in obs],r)
        np.testing.assert_array_equal([float(d['r_kpc']) for d in data],r)
        cases.append(([float(d['bar_kms']) for d in data],[float(d['q_los']) for d in obs]))
        sigma = np.array([float(d['los_err']) for d in obs])
    bar,q = np.array(cases).transpose(1,0,2)
    star = float(b['stars'])
    for rho in (0.,.5,.9):
        cov = np.outer(sigma,sigma)*rho**abs(np.subtract.outer(np.arange(3),np.arange(3)))
        def distances(dc):
            halo = halo_parameters(star,0.,dc)
            speed = np.sqrt(bar**2+dm_v2(r,*halo))*np.sin(np.deg2rad(float(inc)))
            return np.linalg.norm(np.linalg.solve(np.linalg.cholesky(cov),(speed-q).T),axis=0)
        base = distances(0.)
        expected = [float(d['full_distance']) for d in forecasts if d['inc']==inc and
                    d['case']=='32_512' and d['reference']=='Q' and float(d['rho'])==rho]
        np.testing.assert_allclose(base,expected,rtol=1e-10)
        for bound in (.05,.10):
            def loss(dc):
                return distances(dc).max()
            fit = minimize_scalar(loss,bounds=(-bound,bound),method='bounded',options={'xatol':1e-10})
            assert fit.success
            dc = min([0.,-bound,fit.x,bound],key=loss)
            assert loss(dc) <= min(loss(x) for x in np.linspace(-bound,bound,101))+1e-7
            trial = distances(dc)
            mass,_,c = halo_parameters(star,0.,dc)
            results.append(dict(inc=inc,rho=rho,bound=bound,m200=mass,c200=c,dc=dc,
                                base_na=base[0],base_r=base[1],trial_na=trial[0],trial_r=trial[1]))
assert len(results)==12
write_table(out/'alternatives.csv',results)
