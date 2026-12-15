"""Bound opposing asymmetry after allowing a uniform planar frame offset."""
from pathlib import Path
import numpy as np
from n13bounds import optimum,save

src = Path('provenance/results')
angle = np.arange(-5,6)*np.pi/32
unit = np.column_stack((np.cos(angle),np.sin(angle)))
shift = np.array([2.1,-.9])
offset = np.stack([unit@shift,-unit@shift])
test = np.ones((3,2,11))-offset
np.testing.assert_allclose(optimum(test,unit),[0,*shift],atol=1e-8)
test[0,0] += .3
test[0,1] -= .3
assert optimum(test,unit)[0]>.05

rows,summary = [],[]
with np.load(src/'circ_odd_1761639/fields.npz') as f, np.load(src/'lvhis_ring_1761575/rings.npz') as h:
    rr = f['r']
    np.testing.assert_array_equal(rr[:,1],np.arange(392,649,16))
    idx = np.searchsorted(h['r66'][:,1],rr[:,1])
    np.testing.assert_array_equal(h['r66'][idx],rr)
    loc = np.searchsorted(np.unique(rr),rr)
    for bins in (16,32):
        for mode in ('full','outer'):
            passed = []
            group = []
            for eps in (16,32):
                values = f[f's{eps}_{bins}_{mode}']
                for (origin,sky,method),star in zip(f['labels'],values,strict=True):
                    gas = h[f'g66_{eps}_{origin}'][idx]
                    for ml in (.5,.7):
                        g = gas+ml*star[loc]
                        block = g.reshape(-1,2,11)
                        all_dex,x,y = optimum(block,unit)
                        np.testing.assert_allclose(optimum(block+offset,unit)[0],all_dex,atol=1e-7)
                        scores = np.array([optimum(v,unit)[0] for v in g])
                        assert scores.max()<=all_dex+1e-6
                        corrected = g+np.stack([unit@[x,y],-unit@[x,y]])
                        if np.isfinite(all_dex):
                            assert corrected.min()>0
                            np.testing.assert_allclose(np.max(abs(np.log10(
                                corrected[:,:,0]/corrected[:,:,1]))),all_dex,atol=1e-7)
                        ok = scores<=.05
                        passed.append(ok)
                        group.append(dict(bins=bins,mode=mode,eps=eps,origin=origin,sky=sky,
                                          method=method,ml=ml,window=all_dex,ax=x,ay=y,
                                          best=scores.min(),worst=scores.max(),
                                          mids=' '.join(map(str,rr[ok,1]))))
            assert len(group)==256
            rows.extend(group)
            mask = np.array(passed)
            summary.append(dict(bins=bins,mode=mode,any_trial=mask.any(1).sum(),
                                every_triple=mask.all(1).sum(),common=mask.all(0).sum(),
                                common_mids=' '.join(map(str,rr[mask.all(0),1])),
                                one_frame=sum(v['window']<=.05 for v in group),
                                best_window=min(v['window'] for v in group),
                                best_single=min(v['best'] for v in group)))
save('trials.csv',rows)
save('summary.csv',summary)
