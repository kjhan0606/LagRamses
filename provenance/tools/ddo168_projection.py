"""Projected DDO 168 forecast from SPARC errors and frozen model curves."""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from ngc2403_cpu512_radial_holdout import M_PER_KPC
from ngc2403_external_halo import write_table

root,data,out = map(Path,sys.argv[1:])
out.mkdir()
r = np.array([1.24,2.06,2.89])
w = np.array([r[1]-r[2],r[2]-r[0],r[0]-r[1]])/(r[2]-r[0])
assert np.allclose([sum(w),w@r],[0,0])
with (data/'SPARC_Lelli2016c.mrt').open() as stream:
    meta, = [line[:41].split() for line in stream if line[:11].strip()=='DDO168']
assert meta[:7] == ["DDO168","10","4.25","0.21","2","63.0","6.0"]
inc0 = float(meta[5])
with (data/'MassModels_Lelli2016c.mrt').open() as stream:
    errors = [(float(line[19:25]),float(line[33:38])) for line in stream
              if line[:11].strip()=='DDO168' and float(line[19:25]) in r]
rr, sigma = np.array(sorted(errors)).T
np.testing.assert_array_equal(rr,r)
np.testing.assert_array_equal(sigma,[1.50,1.10,1.70])
los_sigma = sigma*np.sin(np.deg2rad(inc0))


def bend(v):
    return 2*np.log10(v)@w


def threshold(v, delta):
    # Exact smallest L-infinity change of one profile to match the other bend.
    direction = np.sign(w)*np.sign(delta)
    if delta==0:
        return 0.
    f = lambda a: bend(v+a*direction)-bend(v)-delta
    result = brentq(f,0.,0.99*v.min())
    assert abs(f(result)) < 1e-11
    return result


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


predictions, forecast, profiles = [],[],[]
for job in ('refine_1755712','mass_1755727','field_1755705'):
    folder = root/('ddo168_'+job)/'products'
    mass = job.startswith('mass')
    curves = read(folder/('accelerations.csv' if mass else 'curves.csv'))
    cols = ['map','inc']+(['logm','halo'] if mass else ['box','cells'])
    for record in read(folder/'bends.csv'):
        rows = sorted([row for row in curves if all(row[k]==record[k] for k in cols)],
                      key=lambda row:float(row['r_kpc']))
        np.testing.assert_array_equal([float(d['r_kpc']) for d in rows],r)
        key = dict(map=record['map'],inc=record['inc'],case='_'.join(record[k] for k in cols[2:]))
        projection = np.sin(np.deg2rad(float(key['inc'])))
        def speed(label):
            g = np.array([float(d[label if mass else label+'_ms2']) for d in rows])
            v = np.sqrt(g*r*M_PER_KPC)/1000
            if not mass:
                np.testing.assert_allclose(v,[float(d[label+'_kms']) for d in rows])
            return v*projection
        q,n = speed('qumond'),speed('nfw')
        gap = bend(q)-bend(n)
        np.testing.assert_allclose(gap,float(record['gap']),atol=1e-12,rtol=0)
        for j,rad in enumerate(r):
            predictions.append(dict(**key,r=rad,sparc_err=sigma[j],los_err=los_sigma[j],
                                    q_los=q[j],nfw_los=n[j],difference=q[j]-n[j]))
        for name,v,delta in [('Q',q,-gap),('NFW',n,gap)]:
            mid = v[1]*np.expm1(delta*np.log(10)/2)
            test = v.copy()
            test[1] += mid
            assert abs(bend(test)-bend(v)-delta)<1e-12
            gradient = 2*w/(np.log(10)*v)
            need = abs(gap)/(3*np.linalg.norm(gradient))
            profiles.append(dict(**key,reference=name,gap=gap,mid_only=mid,
                                 coherent=threshold(v,delta),equal_err_3sigma=need))
            for rho in (0.,.5,.9):
                cov = np.outer(los_sigma,los_sigma)*rho**np.abs(np.subtract.outer(np.arange(3),np.arange(3)))
                err = np.sqrt(gradient@cov@gradient)
                absolute = np.sqrt((q-n)@np.linalg.solve(cov,q-n))
                # Project out a constant and slope in log speed with covariance weighting.
                covlog = cov/np.outer(v,v)
                L = np.linalg.cholesky(covlog)
                A = np.linalg.solve(L,np.column_stack([np.ones(3),r]))
                y = np.linalg.solve(L,np.log(q/n))
                d = np.linalg.norm(y-A@np.linalg.lstsq(A,y,rcond=None)[0])
                np.testing.assert_allclose(d,abs(gap)/err,atol=1e-12)
                forecast.append(dict(**key,reference=name,rho=rho,sigma_dex=err,
                                     bend_distance=d,full_distance=absolute,
                                     chance_correct_equal_priors=ndtr(d/2)))
assert len(predictions)==96 and len(profiles)==64 and len(forecast)==192
for name,rows in [('speeds',predictions),('thresholds',profiles),('forecast',forecast)]:
    write_table(out/(name+'.csv'),rows)
summary = []
for case in ('32_512','all'):
    for inc in ('46.5','63.0'):
        pick = lambda rows: [a for a in rows if (case=='all' or a['case']==case) and a['inc']==inc]
        subset = pick(profiles)
        for rho in (0.,.5,.9):
            group = [a for a in pick(forecast) if a['rho']==rho]
            entry = dict(case=case,inc=inc,rho=rho)
            for field in ('bend_distance','full_distance','sigma_dex','mid_only','coherent','equal_err_3sigma'):
                values = [abs(a[field]) for a in (group if field in group[0] else subset)]
                entry[field+'_min'],entry[field+'_max'] = min(values),max(values)
            summary.append(entry)
write_table(out/'summary.csv',summary)
