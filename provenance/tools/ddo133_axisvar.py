"""Paired orientation and twist contributions to recovered spectral coefficients."""
import csv
import sys
from pathlib import Path
import numpy as np


def decompose(y):
    # [axis, twist, paired placement, radius, coefficient]
    assert y.shape[:2]==(4,3) and np.isfinite(y).all()
    grand = y.mean((0,1),keepdims=True)
    axis = y.mean(1,keepdims=True)-grand
    twist = y.mean(0,keepdims=True)-grand
    joint = y-grand-axis-twist
    np.testing.assert_allclose(joint.mean(0),0,atol=1e-11)
    np.testing.assert_allclose(joint.mean(1),0,atol=1e-11)
    def power(x):
        return np.mean(np.sum(x*x,axis=-1))
    parts = np.array([power(x) for x in (axis,twist,joint)])
    np.testing.assert_allclose(parts.sum(),power(y-grand),atol=1e-14)
    return parts


def check():
    i,j = np.indices((4,3))
    a,b = i-1.5,j-1
    for k,x in enumerate((a,b,a*b)):
        p = decompose((x+13.)[:,:,None,None,None])
        np.testing.assert_allclose(p/p.sum(),np.eye(3)[k],atol=1e-12)


def save(file,rows):
    with file.open('x') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def scores(key,y,ref):
    p=decompose(y)
    gap=np.mean(np.sum(ref**2,axis=-1))**.5
    assert gap>0 and p.sum()>0
    return dict(**key,axis_rms=p[0]**.5,twist_rms=p[1]**.5,interaction_rms=p[2]**.5,
                axis_share=p[0]/p.sum(),twist_share=p[1]/p.sum(),interaction_share=p[2]/p.sum(),
                total_rms=p.sum()**.5,q_sphere_rms=gap,ratio=p.sum()**.5/gap)


check()
src,out=map(Path,sys.argv[1:])
out.mkdir()
rows,summary=[],[]
with np.load(src) as z:
    names=list(z['names'])
    ix=[names.index(f'a{a}_s{s}') for a in (-30,15,60,105) for s in (-30,0,30)]
    assert len(set(ix))==12 and names[:2]==['q','sphere']
    for j,age in enumerate(z['ages']):
        pooled={}
        for tag in ('NA','R'):
            for centre in (0,9):
                raw=z[f'{tag}_{centre}_trials'][:,j]
                assert raw.shape==(17,144,6,7) and np.min(raw[...,1])>0
                for metric,x in [('C1',raw[...,1:2]),('m3',raw[...,3:5]),
                                 ('bend',-np.diff(np.log10(raw[...,1:2]),n=2,axis=2))]:
                    y=x[ix].reshape(4,3,*x.shape[1:])
                    ref=x[0]-x[1]
                    rows.append(scores(dict(age=age,metric=metric,tag=tag,centre=centre),y,ref))
                    pooled.setdefault(metric,[]).append((y,ref))
        for metric,pairs in pooled.items():
            y,ref=zip(*pairs)
            row=scores(dict(age=age,metric=metric),np.concatenate(y,axis=2),np.concatenate(ref))
            summary.append(row)
            print(age,metric,*[round(float(row[k]),5) for k in ('axis_share','twist_share','interaction_share','ratio')])
save(out/'summary.csv',summary)
save(out/'views.csv',rows)
