"""Compare ring signatures with the final refinement crossing the outer aperture."""
import json
from pathlib import Path
import numpy as np
from peak_disc_edge import columns, radial, r, w

def signature(v):
    n,q,nr,qr=v
    halo=q*q-n*n
    assert np.all(halo>0)
    fixed=np.sqrt(halo+nr*nr)
    def change(speed):
        return 2*w@np.log10(speed/q)
    return dict(q_dex=change(qr),fixed_dex=change(fixed),gap_dex=change(qr)-change(fixed),
                gap_kms=(qr-fixed).tolist(),q_change_kms=(qr-q).tolist())

ix=r[-3:]
ref=np.genfromtxt('reference.tsv',names=True)
k=np.searchsorted(ref['r'],ix)
np.testing.assert_allclose(ref['r'][k],ix)
truth=signature([ref[key][k] for key in ('smooth_N','smooth_Q','ring_N','ring_Q')])
old=json.loads(Path('previous.json').read_text())
np.testing.assert_allclose(truth['gap_dex'],old['isolated']['shape_difference'],atol=1e-14)
out={'r_kpc':ix.tolist(),'isolated':truth}
levels=tuple(map(int,Path('levels.txt').read_text().split()))
assert levels in ((19,20,21),(22,))
for lev in levels:
    level={}
    fields={}
    for mesh in ('wide','edge'):
        for source in ('smooth','ring'):
            a=radial(columns(f'{mesh}_{source}/plane{lev}.txt',lev,mesh=='edge'),2048)
            fields[mesh,source]=a[-3:]
        def sample(stride):
            speeds=np.vstack([(fields[mesh,s][:,::stride].mean(1).T*ix)**.5 for s in ('smooth','ring')])
            return signature(speeds)
        if mesh=='wide' and str(lev) in old:
            np.testing.assert_allclose(sample(16)['gap_dex'],old[str(lev)]['shape_difference'],rtol=0,atol=1.e-7)
        result=sample(1)
        result.update(sampling_dex=result['gap_dex']-sample(2)['gap_dex'],
                      error_dex=result['gap_dex']-truth['gap_dex'])
        level[mesh]=result
    a,b=level['wide'],level['edge']
    level['edge_minus_wide_dex']=b['gap_dex']-a['gap_dex']
    level['boundary_fraction']=level['edge_minus_wide_dex']/abs(truth['gap_dex'])
    level['boundary_max_kms']=float(np.max(abs(np.array(b['gap_kms'])-a['gap_kms'])))
    level['ray_max_q_change_kms']=float(np.max(abs(sum(
        (1 if m=='edge' else -1)*(1 if s=='ring' else -1)*np.sqrt(ix[:,None]*fields[m,s][:,:,1])
        for m,s in fields))))
    out[str(lev)]=level
print(json.dumps(out,indent=2,allow_nan=False))
