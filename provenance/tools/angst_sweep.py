"""Compare the same sky apertures across alternative disc geometries."""
from pathlib import Path
import sys
import numpy as np
from vla_angst_metadata import read_csv,write_csv

root = Path('provenance/results')
angles = read_csv(root/'angst_odd_1764021/angles.csv')
beams = read_csv(root/'vla_angst_light_1763831/beams.csv')
grids = []
for path in sys.argv[1:]:
    with np.load(Path(path)/'rays.npz') as a:
        np.testing.assert_array_equal(a['radii'],[40,72,104])
        phi = a['phi']
        np.testing.assert_allclose(phi,np.deg2rad(np.arange(360)))
        grids.append({k:a[k] for k in a.files if k.startswith(('1_','2_'))})
assert len(grids)==2 and len(grids[0])==32 and grids[0].keys()==grids[1].keys()


def curvature(a,mask):
    sides = (a[...,mask].mean(-1)-a[...,np.roll(mask,180)].mean(-1))/2
    b,q,g = sides@np.array([-.5,1.,-.5])
    np.testing.assert_allclose(b,g,atol=1e-12)
    return np.array([q,g])


rows,details = [],[]
for p in angles:
    if p['ml']!='0.5':
        continue
    name = p['name']
    angles_for_name = [a for a in beams if a['name'].replace(' ','')==name and a['weighting']=='natural']
    assert len(angles_for_name)==8
    key = {k:p[k] for k in ('name','bins','phase','pa','coverage','lit','projection')}
    samples = []
    for a in angles_for_name:
        sky = float(a['pa_deg'])+np.rad2deg(np.arctan2(float(a['axis'])*np.sin(phi),np.cos(phi)))
        delta = (sky-float(p['pa'])+180)%360-180
        mask = np.floor(np.round(delta*int(p['bins'])/360+.5,10))==0
        assert mask.any() and not (mask&np.roll(mask,180)).any()
        prefix = a['isophote']+'_'+a['thickness']
        for ml in ('0.5','0.7'):
            idx = f'{prefix}_{name}_{ml}_0'
            base,fine = [curvature(bank[idx],mask) for bank in grids]
            if prefix=='1_25p5_0.2':
                np.testing.assert_allclose(fine[0]-fine[1],float(p['diff' if ml=='0.5' else 'alt']),atol=1e-12)
                if ml=='0.5':
                    np.testing.assert_allclose(base[0]-base[1],float(p['base']),atol=1e-12)
            samples.append([base,fine])
            details.append(dict(**key,iso=prefix,ml=ml,base_q=base[0],base_h=base[1],fine_q=fine[0],fine_h=fine[1]))
    q,h = np.array(samples).transpose(2,0,1)
    d = q-h
    sep = max(q.min()-h.max(),h.min()-q.max())
    rows.append(dict(**key,low=d.min(),high=d.max(),paired=int(d.min()>0 or d.max()<0),
                     max_mesh=max(abs(d[:,1]-d[:,0])),gap=sep,separate=int(sep>0),
                     qmin=q.min(),qmax=q.max(),hmin=h.min(),hmax=h.max()))
assert len(rows)==72 and len(details)==1152
summary = []
for name in ('DDO99','DDO190'):
    for cut in (.5,.75):
        for bins in ('12','24'):
            for phase in ('0.0','0.5'):
                group = [a for a in rows if (a['name'],a['bins'],a['phase'])==(name,bins,phase)
                         and a['lit']=='1' and float(a['coverage'])>=cut]
                summary.append(dict(name=name,cut=cut,bins=bins,phase=phase,n=len(group),
                                    paired=sum(a['paired'] for a in group),
                                    separate=sum(a['separate'] for a in group),
                                    separated_pa=' '.join(a['pa'] for a in group if a['separate'])))
write_csv(Path('details.csv'),details)
write_csv(Path('ranges.csv'),rows)
write_csv(Path('summary.csv'),summary)
