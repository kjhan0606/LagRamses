"""Test whether changes in stellar normalization absorb the odd QUMOND force signal."""
from pathlib import Path
import numpy as np
from lvhis_na import save
base = Path('provenance/results')
def bend(a):
    d = (a[:,0]-a[:,1])/2
    return d[2:5]-(d[:3]+d[4:])/2
def rms(a):
    return np.sqrt(np.mean(a**2))
def fit(z,t):
    assert (t*t).sum()>0
    shift = np.clip(np.sum(z*t)/np.sum(t*t),-.1,.1)
    return shift,z-shift*t

assert abs(fit(np.arange(4)*.03,np.arange(4))[0]-.03)<1e-12
assert fit(np.arange(4)*2.,np.arange(4))[0]==.1
rows,summary = [],[]
with np.load(base/'hgz_1762299/forces.npz') as z, np.load(base/'hgq_1762368/forces.npz') as f:
    np.testing.assert_array_equal(f['r'],z['r'])
    for h in (4,8):
        gas,star = z[f'0.5_tan_1_25p5_0.2_{h}_isolated']
        raw,adjusted = {},{}
        for mesh in ('base','wide','fine'):
            a,q = f[f'{mesh}_{h}']
            raw[mesh] = bend(q-a)
            for comp in (4,8):
                other_gas,other_star = z[f'0.5_tan_1_25p5_0.2_{comp}_isolated']
                delta = bend(other_gas-gas+.6*(other_star-star))
                t = bend(other_star)
                ml,residual = fit(raw[mesh]-delta,t)
                np.testing.assert_allclose(residual,raw[mesh]-bend(other_gas-gas+(.6+ml)*other_star-.6*star),atol=1e-12)
                adjusted[mesh,comp] = residual
                rows.append(dict(h=h,comp=comp,mesh=mesh,ml=.6+ml,before=rms(raw[mesh]),
                                 after=rms(residual),ratio=rms(residual)/rms(raw[mesh])))
        for comp in (4,8):
            b,w,v = [adjusted[k,comp] for k in ('base','wide','fine')]
            summary.append(dict(h=h,comp=comp,before=rms(raw['fine']),after=rms(v),
                                box=rms(w-b),resolution=rms(v-b),
                                m72=rms(v[0]),m88=rms(v[1]),m104=rms(v[2])))
save('summary.csv',summary)
save('cases.csv',rows)
