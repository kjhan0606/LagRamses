"""Compare nonlinear tracer harmonics with independent forcing ages."""
import csv
from itertools import product
import numpy as np

widths=(11,16.5)
times=range(10,121,10)
domains=list(product((64,76,88),(210,198,186)))
wide=domains[0]
norm=np.linalg.norm
raw={}
for w in widths:
    with open(f"{w}.csv") as f:
        for r in csv.DictReader(f):
            key=(r['law'],w,(int(r['inner']),int(r['outer'])),int(r['myr']),float(r['ring']))
            if key in raw:
                raise ValueError(key)
            raw[key]=complex(float(r['real']),float(r['imag']))
vectors={k:np.array([raw[k+(a,)] for a in range(110,166,11)])
         for k in product('qd',widths,domains,times)}
assert len(raw)==6*len(vectors) and np.isfinite(list(vectors.values())).all()

rows=[]
for cut,law,w,t in product((0,1),'qd',widths,times):
    other='d' if law=='q' else 'q'
    def v(model,profile=w,age=t,domain=wide):
        return vectors[model,profile,domain,age][cut:6-cut]
    target=v(law)
    paired=norm(target-v(other))
    age_only,age=min((norm(target-v(other,w,s)),s) for s in times)
    best,profile,epoch=min((norm(target-v(other,u,s)),u,s) for u,s in product(widths,times))
    # Repeat on identical numerical domains for the two laws. Never fit a wall location.
    def match(domain):
        return min(norm(v(law,domain=domain)-v(other,u,s,domain)) for u,s in product(widths,times))
    distances=[match(d) for d in domains]
    shift=max(norm(target-v(law,domain=d)) for d in domains[1:4] if d[1]!=186)
    if not 0<=best<=age_only<=paired or paired==0:
        raise ValueError('Inconsistent candidate sets')
    rows.append(dict(rings=6-2*cut,source=law,width=w,myr=t,paired=paired,
                     age_only=age_only,best_age=age,best=best,best_width=profile,
                     best_myr=epoch,retained=best/paired,min_domain=min(distances),
                     max_domain=max(distances),near_wall_shift=shift))
with open('matches.csv','x') as f:
    writer=csv.DictWriter(f,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
for n,law in product((6,4),'qd'):
    for t in (30,60,90,120):
        group=[r for r in rows if r['rings']==n and r['source']==law and r['myr']==t]
        print(n,law,t,*[tuple(round(r[k],4) for k in ('paired','age_only','best','best_myr','near_wall_shift')) for r in group])
