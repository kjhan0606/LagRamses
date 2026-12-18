"""Numerical anisotropy in the response of a synthetic axisymmetric disc."""
import csv
import json
from pathlib import Path
import numpy as np
from peak_disc_edge import columns, radial, r, w

n=2048
ix=r[-3:]
rows=[]
curves={}
def response(raw,half):
    # Average accelerations at opposite points. The sector endpoint
    # weights implement trapezoidal integration over both 45 degree arcs.
    a=.5*(raw[:,:,:n//2]+raw[:,:,n//2:])
    if half is None:
        a=a.mean(2,keepdims=True)
    elif half:
        padded=np.pad(a,((0,0),(0,0),(half,half)),mode='wrap')
        a=np.lib.stride_tricks.sliding_window_view(padded,2*half+1,axis=2)
        a=(a.sum(3)-.5*(a[:,:,:,0]+a[:,:,:,-1]))/(2*half)
    sn,sq,rn,rq=a
    assert (sq>sn).all() and (a>0).all()
    return w@np.log10(rq/(rn+sq-sn))

for root in sorted(Path('.').glob('bank_*')):
    old=json.loads((root/'summary.json').read_text())
    ref=old['isolated']['gap_dex']
    levels=sorted(k for k in old if k.isdigit())
    assert levels==(['22'] if root.name=='bank_1776892' else ['19','20','21'])
    for level in levels:
        fields={}
        for mesh in ('wide','edge'):
            planes=[root/f'{mesh}_{source}/plane{level}.txt' for source in ('smooth','ring')]
            fields[mesh]=np.concatenate([radial(columns(p,int(level),mesh=='edge'),n,ix).transpose(2,0,1)
                                         for p in planes])
        for view,half in [('pair',0),('sector',n//16),('full',None)]:
            wide,edge=[response(fields[m],half) for m in ('wide','edge')]
            if half is None:
                for m,gap in [('wide',wide),('edge',edge)]:
                    np.testing.assert_allclose(gap,old[level][m]['gap_dex'],rtol=0,atol=2e-14)
            for mesh,gap in [('wide',wide),('edge',edge),('shift',edge-wide)]:
                k=f'{root.name}_{level}_{view}_{mesh}'
                curves[k]=gap
                coeff=2*np.fft.rfft(gap)/len(gap)
                rows.append(dict(job=root.name[5:],level=level,view=view,mesh=mesh,
                    mean_dex=gap.mean(),min_dex=gap.min(),max_dex=gap.max(),
                    p95_abs_over_ref=np.percentile(abs(gap),95)/abs(ref),
                    max_abs_over_ref=max(abs(gap))/abs(ref),
                    reversed_fraction=np.mean(gap*ref<0) if mesh!='shift' else '',
                    m2_over_ref=abs(coeff[1]/ref) if half is not None else '',
                    m4_over_ref=abs(coeff[2]/ref) if half is not None else ''))
assert len(rows) in (54,63)
for view in ('pair','sector','full'):
    for mesh in ('wide','edge','shift'):
        for level in ('19','20','21'):
            a,b=[curves[f'bank_{j}_{level}_{view}_{mesh}'] for j in (1776649,1776944)]
            print(level,view,mesh,float(max(abs(a-b))),float(max(abs(a-b))/abs(ref)))
with open('orientation.tsv','x') as f:
    writer=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
np.savez('contrasts.npz',**curves)
