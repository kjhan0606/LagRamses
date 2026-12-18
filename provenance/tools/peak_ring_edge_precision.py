"""Use a common noise metric for ring contrasts on two refinement layouts."""
import csv
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.interpolate import PchipInterpolator
from peak_disc_edge import columns,radial
from ngc2403_joint_shape import ring_covariances

t=np.genfromtxt('reference.tsv',names=True)
with ZipFile('Rotmod_LTG_official.zip') as z:
    name,=[p for p in z.namelist() if Path(p).name=='NGC2403_rotmod.dat']
    with z.open(name) as f:
        r,e=np.loadtxt(f,usecols=(0,2),unpack=True)
sel=(r>=min(t['r']))&(r<=max(t['r']))
r,e=r[sel],e[sel]
assert len(r)==14 and min(e)>0
X=np.column_stack([np.ones_like(r),np.log(r/2.18)])
with open('precision.tsv') as f:
    previous={float(d['corr_kpc']):float(d['local_distance']) for d in csv.DictReader(f,delimiter='\t')
              if d['scenario']=='ring_vs_fixed' and d['interpolation']=='pchip'}
def interp(v):
    return PchipInterpolator(t['r'],v)(r)
halo=t['smooth_Q']**2-t['smooth_N']**2
assert np.all(halo>0)
fixed=interp(np.sqrt(t['ring_N']**2+halo))
target=interp(t['ring_Q'])
signal=2*np.log10(target/fixed)
def samples(lev,mesh):
    fields=[]
    for src in ('smooth','ring'):
        c=columns(f'planes/{mesh}_{src}/plane{lev}.txt',lev,mesh=='edge')
        fields.extend((radial(c,2048,r).mean(axis=1)*r[:,None]).T)
    n,q,nr,qr=fields
    assert np.all(q>n)
    # First recipe re-matches the smooth curve at each resolution.
    # Second uses the same isolated halo for both, subtracting the smooth mismatch.
    h=interp(halo)
    return {'rematched':np.log10(qr/(nr+q-n)),
            'common':np.log10(qr/(nr+h))-np.log10(q/(n+h))}
levels=tuple(map(int,Path('levels.txt').read_text().split()))
assert levels in ((19,20,21),(22,))
rows=[]
for lev in levels:
    wide,edge=[samples(lev,k) for k in ('wide','edge')]
    for length,C in ring_covariances(r,e).items():
        scale=2/(target*np.log(10))
        L=np.linalg.cholesky(C*scale[:,None]*scale[None,:])
        basis=np.linalg.solve(L,X)
        def project(v):
            y=np.linalg.solve(L,v)
            return y-basis@np.linalg.lstsq(basis,y,rcond=None)[0]
        ref=project(signal)
        norm=np.linalg.norm
        np.testing.assert_allclose(norm(ref),previous[length],rtol=1e-10)
        for recipe in wide:
            u,v=project(wide[recipe]),project(edge[recipe])
            rows.append(dict(level=lev,recipe=recipe,length=length,ref=norm(ref),wide=norm(u),edge=norm(v),
                edge_shift=norm(v-u),wide_error=norm(u-ref),edge_error=norm(v-ref),
                edge_shift_fraction=norm(v-u)/norm(ref),projection_on_ref=(v-u)@ref/(ref@ref)))
with open('distances.tsv','x') as f:
    writer=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
out={}
for lev in levels:
    group=[d for d in rows if d['level']==lev]
    out[lev]={k:[min(d[k] for d in group),max(d[k] for d in group)] for k in list(rows[0])[3:]}
print(json.dumps(out,indent=2,allow_nan=False))
