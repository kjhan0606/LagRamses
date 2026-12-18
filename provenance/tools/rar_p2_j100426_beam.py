"""Flag-4 imaging only. Compare mock first moments with a fixed footprint."""
from pathlib import Path
import numpy as np
from scipy.special import ndtr,logsumexp
import rar_paper2_wallaby_mock_velocity as m
from rar_p2_j100426_shape import circular,source,meta,base

source.update(ra=meta['ra'],dec=meta['dec'])
name=source['name']
def one(path,variant=None):
    row,=[r for r in m.read(base/path) if r['name']==name and
          (variant is None or r['variant']==variant)]
    assert row.get('team_release',source['team_release'])==source['team_release']
    return row
mom=one('rar_p2_wallaby_maps_1768714/manifest.csv')
chan=one('rar_p2_wallaby_chancount_1768961/manifest.csv')
assert mom['file'].endswith('_mom0.fits') and chan['file'].endswith('_chan.fits')
data=m.read_maps(source,{name:mom},{name:chan},Path('maps'),Path('counts'))
fit=one('rar_p2_wallaby_optgeom_additional_20261217/geometry_fits.csv','r_outer')
gas=[r for r in m.read(base/'rar_p2_wallaby_hi_radial_1769213/hi_profiles.csv')
     if r['name']==name and r['variant']=='nominal']
field=m.spatial_setup(source,data,fit,gas)
cal=one('wallaby_dr1_paper2_flux/flux.csv')
quality=one('wallaby_dr1_paper2_source_quality/quality.csv')
assert float(quality['qflag'])==4
rms=float(quality['rms'])*float(cal['f_sum_corr'])/float(cal['f_sum'])
radii=(np.arange(5)+.5)*field['beam']
dv=m.C*m.CHANNEL_HZ/float(cal['freq'])
rng=np.random.default_rng(20261220)
n=1024
ids=rng.permutation(4096)[:n]
window=max(np.quantile(a[ids],.999) for pair in circular.values() for a in pair)*np.sqrt(1-field['q']**2)*1.35+5*max(m.SIGMAS)+25
resp=m.channel_response(dv,window)
disp=rng.choice(m.SIGMAS,n)
sys=rng.normal(0.,5.,n)
slope=rng.uniform(-.2,.2,n)
print('beam, channel, half window, rms, pixel counts',field['beam'],dv,window,rms,field['pixels'])
pred={}
for p in m.PRIORS:
    q,h=circular[p][:,ids]
    for drop in (0,1):
        diff=np.diff(np.eye(5-drop),n=3,axis=0)
        v=(q-h)[:,drop:]
        local=(v@diff.T)@np.linalg.solve(diff@diff.T,diff)
        np.testing.assert_allclose(local@np.vander(np.arange(5-drop),3),0,atol=1e-11)
        delta=np.pad(local,((0,0),(drop,0)))
        for kind,curves in [('local',[(q+h+delta)/2,(q+h-delta)/2]),('full',[q,h])]:
            if kind=='full' and drop:
                pred[p,kind,drop]=pred[p,kind,0][:,:,1:]
                continue
            values=[]
            for a in curves:
                assert a.min()>0
                x,lost,invalid=m.predict(field,radii,a,resp,disp,sys,slope)
                assert np.isfinite(x).all()
                print(p,kind,drop,'max lost and unsupported brightness',lost.max(),invalid.max(),flush=True)
                values.append(x[:,drop:])
            pred[p,kind,drop]=np.stack(values)
scores=[]
for mode in m.NOISE_MODELS:
    cov=m.noise_covariance(data,field,rms,resp[0],mode)
    np.savetxt(mode+'.csv',cov,delimiter=',')
    noise=rng.multivariate_normal(np.zeros(5),cov,size=(2,n))
    signs=rng.choice([-1.,1.],size=(2,n,1))
    for drop in (0,1):
        c=cov[drop:,drop:]
        for kind in ('full','local'):
            lib=np.concatenate([pred[p,kind,drop][:,:n//2] for p in m.PRIORS],axis=1)
            test=np.concatenate([pred[p,kind,drop][:,n//2:] for p in m.PRIORS],axis=1)
            y=(signs*test+noise[:,:,drop:]).reshape(-1,5-drop)
            ll=[logsumexp(m.loglikelihood(y,x,c),axis=1) for x in lib]
            pick=(ll[0]>ll[1]).reshape(2,n)
            for j,p in enumerate(m.PRIORS):
                a,b=pick[:,j*n//2:(j+1)*n//2].mean(axis=1)
                delta=pred[p,kind,drop][0]-pred[p,kind,drop][1]
                dist=np.linalg.norm(np.linalg.solve(np.linalg.cholesky(c),delta.T),axis=0)
                assert np.isfinite(dist).all()
                scores.append(dict(noise=mode,contrast=kind,rings=5-drop,prior=p,
                    median_d=np.median(dist),known=ndtr(dist/2).mean(),correct_q=a,
                    correct_nfw=1-b,balanced=(a+1-b)/2))
m.write('beam.csv',scores)
