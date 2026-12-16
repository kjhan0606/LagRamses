"""Require one stellar normalization to match every opposite ray at all three radii."""
from pathlib import Path
import sys
import numpy as np
from vla_angst_metadata import read_csv,write_csv

root = Path('provenance/results')
beams = read_csv(root/'vla_angst_light_1763831/beams.csv')
angles = read_csv(root/'angst_odd_1764021/angles.csv')
phi = np.deg2rad(np.arange(360))
unit = np.stack([np.cos(phi),np.sin(phi)])
limit = 10**.05


def feasible(left,right):
    # Columns correspond to M/L = 0.5 and 0.7. Intersect linear inequalities.
    lo,hi = 0.,1.
    for vals in (left,right,limit*left-right,limit*right-left):
        a,b = vals.reshape(-1,2).T
        slope = b-a
        if np.any((slope==0)&(a<0)):
            return None
        pos,neg = slope>0,slope<0
        if pos.any():
            lo = max(lo,(-a[pos]/slope[pos]).max())
        if neg.any():
            hi = min(hi,(-a[neg]/slope[neg]).min())
    if lo>hi:
        return None
    t = (lo+hi)/2
    a,b = [v@np.array([1-t,t]) for v in (left,right)]
    if min(a.min(),b.min())<=0:
        return None
    assert abs(np.log10(a/b)).max()<=.05+1e-11
    return .5+.2*lo,.5+.2*hi


assert feasible(np.array([[.8,1.2]]),np.ones((1,2))) is not None
assert feasible(np.array([[.8,1.2],[.5,.9]]),np.ones((2,2))) is None
assert feasible(-np.ones((1,2)),-np.ones((1,2))) is None
rows = []
for folder,dx in zip(sys.argv[1:],(8,4),strict=True):
    with np.load(Path(folder)/'planes.npz') as planes,np.load(Path(folder)/'rays.npz') as rays:
        assert planes['dx']==dx
        np.testing.assert_array_equal(rays['radii'],[40,72,104])
        np.testing.assert_allclose(rays['phi'],phi)
        for a in beams:
            if a['weighting']!='natural' or a['name'] not in ('DDO 99','DDO 190'):
                continue
            name = a['name'].replace(' ','')
            iso = a['isophote']+'_'+a['thickness']
            sky = float(a['pa_deg'])+np.rad2deg(np.arctan2(float(a['axis'])*np.sin(phi),np.cos(phi)))
            keys = [f'{iso}_{name}_{ml}_0' for ml in ('0.5','0.7')]
            raw = np.stack([rays[k][0] for k in keys],axis=-1)
            mid = 320//dx
            frame = np.stack([planes[k][0,:,mid-1:mid+1,mid-1:mid+1].mean(axis=(1,2)) for k in keys])
            for tag,bar in [('raw',raw),('central',raw+(frame@unit).T)]:
                for p in angles:
                    if p['name']!=name or p['ml']!='0.5':
                        continue
                    delta = (sky-float(p['pa'])+180)%360-180
                    mask = np.floor(np.round(delta*int(p['bins'])/360+.5,10))==0
                    x,y = bar[:,mask],np.roll(bar,180,axis=1)[:,mask]
                    assert x.shape==y.shape and x.shape[1]>0
                    for mode,l,r in [('all',x,y),('mean',x.mean(1),y.mean(1))]:
                        interval = feasible(l,r)
                        u,v = l.mean(-1),r.mean(-1)
                        worst = abs(np.log10(u/v)).max() if min(u.min(),v.min())>0 else ''
                        rows.append(dict(name=name,bins=p['bins'],phase=p['phase'],pa=p['pa'],
                            coverage=p['coverage'],lit=p['lit'],dx=dx,iso=iso,frame=tag,mode=mode,
                            count=x.shape[1],ok=int(interval is not None),lo=interval[0] if interval else '',
                            hi=interval[1] if interval else '',worst06=worst))
assert len(rows)==72*2*8*2*2
summary = []
for p in angles:
    if p['ml']!='0.5':
        continue
    key = {k:p[k] for k in ('name','bins','phase','pa','coverage','lit')}
    selected = [a for a in rows if all(a[k]==v for k,v in key.items())]
    for frame in ('raw','central'):
        for mode in ('all','mean'):
            group = [a for a in selected if a['frame']==frame and a['mode']==mode]
            assert len(group)==16
            key[frame+'_'+mode] = sum(a['ok'] for a in group)
    summary.append(key)
write_csv(Path('details.csv'),rows)
write_csv(Path('ranges.csv'),summary)
