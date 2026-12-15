"""Compare L6-L8 stellar support at both retrospective birth positions."""
import csv
import sys
from pathlib import Path
import numpy as np
from qumond_sitehistory import history,measure,save,close


def residual(pos,mass,v):
    # Weighted affine velocity field. Require at least four residual degrees of freedom.
    w=np.sqrt(mass/mass.sum())[:,None]
    x=np.column_stack([np.ones(len(pos)),pos])*w
    y=v*w
    coeff,_,rank,_=np.linalg.lstsq(x,y,rcond=None)
    if rank<4 or len(v)<8:
        return None
    return max(np.linalg.norm(y-x@coeff,axis=0))


live,seven,eight=map(Path,sys.argv[1:])
folders={6:live/'l6/seed',7:seven/'l7/seed',8:eight/'l8/seed'}
centers={'central':np.full(3,.53125)}
for level,name in [(7,'site'),(8,'site8')]:
    row=np.loadtxt(folders[level]/'sinks_epoch_00010.tsv',ndmin=2)
    assert len(row)==1
    centers[name]=row[0,4:7]
    print(name,centers[name],flush=True)
with open('old.csv') as f:
    old={(int(r['level']),int(r['step']),r['center'],float(r['kpc'])):r for r in csv.DictReader(f)}
assert len(old)==36
native=[]
common=[]
clock={}
for level,root in folders.items():
    for step,(pos,data,a,cal,rows) in history(root,level).items():
        close([a,cal],clock.setdefault(step,[a,cal]),rtol=1e-7,atol=0)
        native.extend(rows)
        kpc=16000*a
        print('native',level,step+1,sum(r['max_sigma']>20 for r in rows),len(rows),
              max(r['max_sigma'] for r in rows),flush=True)
        if step==4 and level==8:
            print('separation_kpc',kpc*np.linalg.norm(centers['site']-centers['site8']))
        for name,center in centers.items():
            for size in (5.,10.,20.):
                x=(pos-center)*kpc
                sel=(abs(x)<size/2).all(1)
                r=dict(level=level,step=step+1,center=name,kpc=size,density=0.,passes=False,
                       count=0,mass=0.,affine_residual=None)
                if sel.any():
                    r.update(measure(data,sel))
                    density=cal*r['mass']*(kpc/size)**3
                    sig=residual(x[sel],data[0][sel],data[1][sel])
                    assert sig is None or sig<=r['max_sigma']+1e-8
                    r.update(density=density,passes=density>.1 and r['max_sigma']>20,affine_residual=sig)
                if level<8 and name!='site8':
                    for key,s in old.pop((level,step+1,name,size)).items():
                        if key in ('center','passes','axis'):
                            assert s==str(r.get(key,''))
                        elif s:
                            close(float(s),r[key],atol=1e-10,rtol=1e-9)
                        else:
                            assert r.get(key) is None
                if step==4 and name!='central':
                    print(level,name,size,r['count'],r.get('max_sigma'),r['affine_residual'],r['passes'])
                common.append(r)
assert not old and len(common)==81 and len(native)==1752
save('native.csv',native)
save('common.csv',sorted(common,key=lambda r:-len(r)))
