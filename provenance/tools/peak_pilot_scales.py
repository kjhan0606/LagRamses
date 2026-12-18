"""Paired volume statistics on the L13 gas fields before gravity evolution."""
import csv
import json
from pathlib import Path
import numpy as np
from qumond_peak_zoom_registration import FIELDS,cube
from ramses_snapshot_units import CRITICAL_DENSITY_H1,M_PER_KPC

root=Path('zoom')
meta=json.loads((root/'summary.json').read_text())
assert meta['site']=='l_PP'
refs={(a['model'],a['radius']):a for a in json.loads(Path('flux.json').read_text()) if a['level']==13}
xyz=(np.array(meta['original_xyz'])+meta['shift_xyz'])%256
offset=np.indices((9,)*3).reshape(3,-1).T-4
parent=offset[(offset**2).sum(axis=1)<=16]
assert len(parent)==257
sub=np.indices((32,)*3).reshape(3,-1).T
index=(parent[:,None,:]*32+sub).reshape(-1,3)
fields={}
checks=[]
for model in 'ql':
    folder=root/model/'ics/level_013'
    mask,h=cube(folder/'ic_refmap')
    if model=='q':
        geometry=h[:8]
    assert geometry==h[:8]
    origin=xyz*32-np.rint(np.array(h[4:7])/h[3]).astype(int)
    ix=index+origin
    assert ix.min()>=1 and np.all(ix.max(axis=0)+1<mask.shape[::-1])
    assert np.all(mask.T[tuple(ix.T)]==1)
    data=np.empty((len(index),4))
    for j,name in enumerate(FIELDS):
        a,header=cube(folder/name)
        assert h==header
        data[:,j]=a.T[tuple(ix.T)]
        del a
    assert np.isfinite(data).all() and data[:,0].min()>-1
    # Form -div[(1+delta)(v-v_bulk)] for each aperture, using the
    # same central difference as the independently integrated face flux.
    rates=np.zeros((len(index),2))
    bulks=[]
    selected=[]
    for radius in [2,4]:
        use=np.repeat((parent**2).sum(1)<=radius**2,len(sub))
        selected.append(use)
        m=1+data[use,0]
        bulks.append(np.average(data[use,1:],axis=0,weights=m))
        mass=m.sum()*CRITICAL_DENSITY_H1*(h[10]/100)**2*h[11]*h[3]**3
        np.testing.assert_allclose(mass,refs[model,radius]['mass_msun'],atol=0,rtol=1e-12)
    density,_=cube(folder/FIELDS[0])
    for j in range(3):
        a,_=cube(folder/FIELDS[j+1])
        for sign in [-1,1]:
            nb=ix.copy()
            nb[:,j]+=sign
            loc=tuple(nb.T)
            assert np.all(mask.T[loc]==1)
            m=1+density.T[loc].astype(float)
            v=a.T[loc].astype(float)
            for k,bulk in enumerate(bulks):
                rates[:,k]-=.5*sign*m*(v-bulk[j])
        del a
    rates*=365.25*86400*1e6/(h[3]*h[7]*M_PER_KPC)
    for k,radius in enumerate([2,4]):
        use=selected[k]
        mean=rates[use,k].mean()
        np.testing.assert_allclose(mean,refs[model,radius]['mean_contrast_rate_per_myr'],atol=1e-14,rtol=1e-10)
        checks.append([model,radius,int(use.sum()),mean])
        fields[model,radius]=np.column_stack((data[use],rates[use,k])).reshape(-1,32,32,32,5)
    del data,rates,mask,density,ix
    print(model,'verified',flush=True)


def coarsen(a):
    n=a.shape[1]//2
    return a.reshape(-1,n,2,n,2,n,2,5).mean(axis=(2,4,6))


def measure(a,b):
    x,y=[v.reshape(-1,5) for v in (a,b)]
    xx,yy,xy=[np.einsum('ij,ij->j',u,v)/len(x) for u,v in ((x,x),(y,y),(x,y))]
    return np.stack([xx,yy,xy])


rows=[]
for radius in [2,4]:
    a,b=[fields.pop((model,radius)) for model in 'ql']
    a-=a.mean(axis=(0,1,2,3))
    b-=b.mean(axis=(0,1,2,3))
    total=measure(a,b)
    accum=np.zeros_like(total)
    for lev in range(13,7,-1):
        if lev>8:
            low1,low2=coarsen(a),coarsen(b)
            def detail(v,u):
                n=u.shape[1]
                v.reshape(-1,n,2,n,2,n,2,5)[:]-=u[:,:,None,:,None,:,None,:]
            detail(a,low1)
            detail(b,low2)
        part=measure(a,b)
        accum+=part
        for field,sl in [('density',slice(0,1)),('velocity',slice(1,4)),('compression',slice(4,5))]:
            q,l,c=part[:,sl].sum(axis=1)
            assert q>0 and l>0 and abs(c)<=np.sqrt(q*l)*(1+1e-12)
            rows.append([radius,lev,field,100000/2**lev,np.sqrt(q),np.sqrt(l),c/np.sqrt(q*l),
                         q/total[0,sl].sum(),l/total[1,sl].sum()])
        if lev>8:
            a,b=low1,low2
    np.testing.assert_allclose(accum,total,atol=1e-24,rtol=1e-9)
for path,header,records in [('scales','radius level field cell_ckpc_h rms_q rms_l correlation fraction_q fraction_l',rows),
                            ('checks','model radius cells rate_per_myr',checks)]:
    with open(path+'.csv','x') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        w.writerows(records)
