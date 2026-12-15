"""Paired comparisons of static and projected residuals at two time steps."""
import csv
from pathlib import Path
import sys
import numpy as np


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path,rows):
    with path.open('x') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def rms(x):
    return np.mean(x**2)**.5


def load(path,step):
    rows=read(path/'audit.csv')
    assert len(rows)==288
    assert all(int(x['depth'])==0 and int(x['steps'])*10==step*int(x['myr']) for x in rows)
    for field in ('mass_error','angular_error'):
        assert max(abs(float(x[field])) for x in rows)<1e-11
    assert min(float(x['min_fraction']) for x in rows)>0
    out={}
    with np.load(path/'tracks.npz') as tracks:
        for row in read(path/'bends.csv'):
            origin,gas,law,tag=(row[k] for k in ('origin','gas','law','projection'))
            time=int(row['myr'])
            def velocity(model):
                x=tracks[f'{origin}_{gas}_{model}_{tag}']
                return x if time==0 else x[time//10-1,:,1]
            bend=-np.diff(np.log10(velocity('qumond')/velocity(law)),n=2)
            np.testing.assert_allclose(bend,[float(row[f'r{a}']) for a in (121,132,143,154)],atol=1e-13)
            out[origin,gas,law,tag,time]=bend
    assert len(out)==608
    return out


low,high,out=map(Path,sys.argv[1:])
a,b=load(low,72),load(high,144)
assert set(a)==set(b)
out.mkdir()
rows=[]; stack=[]; shift=[]
maps=['robust','smoothed','normalized','natural']
for law in ('nfw','dc14'):
    for tag in ('pressure','intrinsic','NA','R'):
        times=[0] if tag=='pressure' else list(range(10,121,10))
        for origin in ('p3','iorio'):
            for gas in maps:
                ref=b[origin,gas,law,'cold',0]
                y=np.stack([b[origin,gas,law,tag,t] for t in times])
                coarse=np.stack([a[origin,gas,law,tag,t] for t in times])
                for t,v,w in zip(times,y,coarse,strict=True):
                    rows.append(dict(law=law,tag=tag,origin=origin,gas=gas,myr=t,
                                     cold_rms=rms(ref),projected_rms=rms(v),dt_rms=rms(v-w),
                                     signs=sum(v*ref>0),peak=int(np.argmax(abs(v))==np.argmax(abs(ref))),
                                     cosine=(ref@v)/(np.linalg.norm(ref)*np.linalg.norm(v))))
            v=np.stack([[b[origin,g,law,tag,t] for t in times] for g in maps])
            delta=np.diff(v,axis=0)
            shift.append(dict(law=law,tag=tag,origin=origin,robust_rms=rms(v[0]),
                              beam=rms(delta[0]),mass=rms(delta[1]),structure=rms(delta[2]),
                              total=rms(v[-1]-v[0]),ratio=rms(v[-1]-v[0])/rms(v[0]),
                              map_sign_changes=np.sum(v[-1]*v[0]<0),components=v[0].size))
        block=[x for x in rows if x['law']==law and x['tag']==tag]
        n=len(block)
        assert n==8*len(times)
        def combined(name):
            return rms(np.array([x[name] for x in block]))
        s=dict(law=law,tag=tag,n=n,signs=sum(x['signs'] for x in block),
               peaks=sum(x['peak'] for x in block),negative_cos=sum(x['cosine']<0 for x in block),
               cold=combined('cold_rms'),projected=combined('projected_rms'),
               dt=combined('dt_rms'),dt_ratio=combined('dt_rms')/combined('projected_rms'))
        print(*s.values())
        stack.append(s)
save(out/'cases.csv',rows)
save(out/'summary.csv',stack)
save(out/'maps.csv',shift)
