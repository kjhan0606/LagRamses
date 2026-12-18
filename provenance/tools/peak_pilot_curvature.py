"""Project each L13 sibling octet onto a local plane and test second differences."""
import csv
import json
from pathlib import Path
import numpy as np
from qumond_peak_zoom_registration import cube

with open('scales.csv') as f:
    ref={int(a['radius']):a for a in csv.DictReader(f) if a['level']=='13' and a['field']=='density'}
meta=json.loads(Path('zoom/summary.json').read_text())
assert meta['site']=='l_PP'
xyz=(np.array(meta['original_xyz'])+meta['shift_xyz'])%256
offset=np.indices((9,)*3).reshape(3,-1).T-4
parent=offset[(offset**2).sum(axis=1)<=16]
local=np.indices((16,)*3).reshape(3,-1).T
bits=np.indices((2,)*3).reshape(3,-1).T
basis=(bits-.5)/np.sqrt(2)
np.testing.assert_allclose(basis.T@basis,np.eye(3),atol=1e-14)
octets=(parent[:,None,:]*32+local*2).reshape(-1,3)
indices=(octets[:,None,:]+bits).reshape(-1,3)
results=[]
for model in 'ql':
    folder=Path('zoom',model,'ics/level_013')
    mask,h=cube(folder/'ic_refmap')
    a,h1=cube(folder/'ic_deltab')
    assert h==h1
    origin=xyz*32-np.rint(np.array(h[4:7])/h[3]).astype(int)
    ix=(indices+origin).T.copy()
    assert ix.min()>=1 and np.all(ix.max(axis=1)+1<mask.shape[::-1])
    x=a.T[tuple(ix)].astype(float)
    assert np.all(mask.T[tuple(ix)]==1)
    # Conservative one-ULP envelope only for the final float32 representation.
    def ulp(y):
        return np.spacing(abs(y).astype(np.float32)).astype(float)
    u=ulp(x)
    power=np.zeros_like(x)
    bound=np.zeros_like(x)
    for axis in range(3):
        ix[axis]+=1
        assert np.all(mask.T[tuple(ix)]==1)
        plus=a.T[tuple(ix)].astype(float)
        ix[axis]-=2
        assert np.all(mask.T[tuple(ix)]==1)
        minus=a.T[tuple(ix)].astype(float)
        ix[axis]+=1
        power+=(plus-2*x+minus)**2/3
        bound+=(ulp(plus)+2*u+ulp(minus))**2/3
    for radius in [2,4]:
        selected=np.repeat((parent**2).sum(axis=1)<=radius**2,len(local))
        vals=x.reshape(-1,8)[selected]
        detail=vals-vals.mean(axis=1,keepdims=True)
        gradient=(detail@basis)@basis.T
        residual=detail-gradient
        np.testing.assert_allclose(residual@basis,0,atol=1e-13)
        var=np.mean(detail**2)
        np.testing.assert_allclose(var,np.mean(gradient**2)+np.mean(residual**2),rtol=1e-11,atol=0)
        np.testing.assert_allclose(np.sqrt(var),float(ref[radius]['rms_'+model]),rtol=1e-9,atol=0)
        region=np.repeat(selected,8)
        results.append([model,radius,len(vals),np.sqrt(var),np.mean(residual**2)/var,
                        np.sqrt(np.mean(residual**2)),np.sqrt(np.mean(u[region]**2)),
                        np.sqrt(power[region].mean()),np.sqrt(bound[region].mean())])
    del a,mask
with open('curvature.csv','x') as f:
    w=csv.writer(f)
    w.writerow('model radius octets detail_rms nonlinear_variance_fraction residual_rms ulp_rms second_rms second_ulp_bound'.split())
    w.writerows(results)
