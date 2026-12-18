"""Score fixed angular weights without reading kinematics or refitting."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f,delimiter="\t" if path.endswith(".tsv") else ","))

def key(row):
    return (row['origin'],row['geometry'],int(row['mesh']),float(row.get('box_kpc',64)),
            float(row['co_factor']),row['model'])

def load(path):
    fields={}
    for row in rows(path):
        i,j=int(row['radius_arcsec']),int(row['pair'])
        if i>104 or not 1<=j<=9:
            continue
        assert int(row['covered'])==1 and i in range(40,105,16)
        v=fields.setdefault(key(row),np.full((5,9),np.nan))
        pos=((i-40)//16,j-1)
        assert np.isnan(v[pos])
        v[pos]=(float(row['plus_ms2'])+float(row['minus_ms2']))*5.e11
    assert all(np.isfinite(a).all() for a in fields.values())
    return fields

train=load('radial_samples.csv')
assert len(train)==40
train={k:v for k,v in train.items() if k[4]!=0}
assert len(train)==32
reference={}
for row in rows('signed_forces.csv'):
    i,j=int(row['radius_arcsec']),int(row['pair'])
    v=reference.setdefault(key(row),np.full((3,9,2),np.nan))
    pos=((i-40)//32,j-1,int(row['side']=='-'))
    assert np.isnan(v[pos])
    v[pos]=float(row['raw_inward_ms2'])*1e12
assert len(reference)==24
reference={k:v.mean(2) for k,v in reference.items()}
assert all(np.isfinite(a).all() for a in reference.values())
full=sys.argv[1]=='full'
if full:
    trial=load('fine.csv')
    assert len(trial)==48
else:
    trial={k:v for k,v in reference.items() if k[2]==768}
for k,v in reference.items():
    if k in train or full:
        np.testing.assert_allclose((train if k in train else trial)[k][::2],v,rtol=1e-10,atol=1e-9)
assert train.keys().isdisjoint(trial)
meta=json.loads(Path('weights.json').read_text())
old={r['radii']+'_'+r['remove']:float(r['train_lower']) for r in rows('margins.tsv')}
scores=[]
for name,weight in meta['weights'].items():
    w=np.array(weight)
    if not w.any():
        assert name.endswith('_square') and old[name]==0
        continue
    if not full and len(w)==5:
        continue
    np.testing.assert_allclose(np.linalg.norm(w),1,rtol=1e-12)
    np.testing.assert_allclose(w.sum(1),0,atol=1e-9)
    if name.endswith('02'):
        t=2*np.deg2rad(meta['angles_deg'])
        np.testing.assert_allclose(w@np.column_stack([np.sin(t),np.cos(t)]),0,atol=1e-9)
    for label,group in [('train',train),('box64',{k:v for k,v in trial.items() if k[3]==64}),
                        ('box96',{k:v for k,v in trial.items() if k[3]==96}),('trial',trial),('all',{**train,**trial})]:
        for scope in ('nominal','range'):
            if not full and scope=='range' and label!='train':
                continue
            pairs={}
            for k,v in group.items():
                if scope=='nominal' and k[4]!=1:
                    continue
                if len(w)==3 and len(v)==5:
                    v=v[::2]
                assert v.shape==w.shape
                pairs.setdefault(k[:-1],{})[k[-1]]=float((v*w).sum())
            assert len(pairs)>=4
            q=min(x['qumond'] for x in pairs.values())
            n=max(x['newton'] for x in pairs.values())
            shared=min(x['qumond']-x['newton'] for x in pairs.values())
            if label=='train' and scope=='range':
                np.testing.assert_allclose(q-n,old[name],rtol=1e-8,atol=1e-9)
            scores.append(dict(weights=name,grid=label,CO=scope,count=len(pairs),min_Q=q,max_N=n,
                               margin=q-n,shared_min=shared))
with open('scores.tsv','x') as f:
    writer=csv.DictWriter(f,fieldnames=scores[0].keys(),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(scores)
