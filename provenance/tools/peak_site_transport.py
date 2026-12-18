"""Register initial continuity signs before reading either evolved field."""
import json
from pathlib import Path
import numpy as np
from scipy.fft import irfftn,rfftn
from scipy.ndimage import gaussian_filter
from peak_parent_pair import flux,read
from g434_matched_density import grafic_density
from ramses_snapshot_units import M_PER_KPC

N=256
k=np.rint(N*np.fft.fftfreq(N)).astype(int)
s=k[:,None,None]**2+k[None,:,None]**2+np.arange(N//2+1)**2
kernel=((s>=16)&(s<=112**2))*np.exp(-.5*(2*np.pi/N)**2*s)
sites=dict(np.load('sites.npz',allow_pickle=False))
assert {k:len(v) for k,v in sites.items()}==dict(q=54,l=13610,random=8192)
base=read('baseline.json')
np.testing.assert_array_equal(sites['q'],base['sites_xyz'])
def sample(arr,group):
    return arr[tuple(sites[group].T)]
def counts(q,l):
    assert np.isfinite([q,l]).all() and np.all(q!=0) and np.all(l!=0)
    return {label:int(np.sum((q*sq>0)&(l*sl>0))) for label,sq,sl in
            [('both_in',1,1),('Q_in_L_out',1,-1),('Q_out_L_in',-1,1),('both_out',-1,-1)]}

data={}
for model in 'ql':
    folder=Path('music')/model/'ics/level_008'
    d,h=grafic_density(folder/'ic_deltab')
    assert np.min(d)>-1
    np.testing.assert_allclose(h['cell_mpc']*N*h['h0']/100,100.,rtol=2e-6)
    rate=flux(folder,d,h['cell_mpc'])
    np.testing.assert_allclose(sample(rate,'q'),base[model]['contrast']['flux'],rtol=1e-12,atol=1e-14)
    conv=365.25*86400*1.e6/(h['aexp']*M_PER_KPC)
    for tag,x in [('delta',d),('rate',rate)]:
        full=gaussian_filter(x,1.,mode='wrap')
        if tag=='rate':
            np.testing.assert_allclose(sample(full,'q'),base[model]['smoothed']['flux'],rtol=1e-12,atol=1e-14)
        modes=rfftn(x)
        short=irfftn(modes*kernel)
        # Use the identical discrete smoothing operator for the scale split.
        low=gaussian_filter(irfftn(np.where(s<16,modes,0)),1.,mode='wrap')
        for group in sites:
            for band,field in (('full',full),('short',short),('long',low),('no_long',full-low)):
                data[f'{group}_{band}_{model}_{tag}']=sample(field,group)*(conv if tag=='rate' else 1.)
        del full,low,modes,short
    del d,rate
out={}
for group,coords in sites.items():
    record=out[group]=dict(n=len(coords))
    for band in ('full','short','long','no_long'):
        q,l=[data[f'{group}_{band}_{m}_rate'] for m in 'ql']
        r=record[band]=counts(q,l)
        assert sum(r.values())==len(coords)
        for m,x in zip('ql',(q,l)):
            ref=data[f'{group}_full_{m}_rate']
            r[m]=dict(median_rate_per_myr=np.median(x),opposite_full=int(np.sum(ref*x<0)),
                      opposite_delta=int(np.sum(x*data[f'{group}_{band}_{m}_delta']<0)))
assert out['q']['full']['Q_in_L_out']+out['q']['full']['Q_out_L_in']==23
np.savez_compressed('rates.npz',**data)
print(json.dumps(out,indent=2,allow_nan=False))
