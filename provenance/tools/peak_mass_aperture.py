"""Measure nested spherical means on actual l_PP density and velocity inputs."""
from pathlib import Path
import csv
import json
import numpy as np
from qumond_peak_zoom_registration import cube,FIELDS
from peak_mass_weights import weights

root=Path('zoom')
meta=json.loads((root/'summary.json').read_text())
assert meta['site']=='l_PP'
centre=(np.array(meta['original_xyz'])+meta['shift_xyz'])%256
with open('mass.csv') as f:
    refs={(float(a['mass_msun']),a['field'],a['window']):a for a in csv.DictReader(f)}
assert len(refs)==20


rows=[]
for level in [12,13]:
    dx=100/2**level
    path=root/'q/ics'/f'level_{level:03d}'
    mask,h=cube(path/'ic_refmap')
    other,h2=cube(root/'l/ics'/path.name/'ic_refmap')
    assert h[:8]==h2[:8] and np.array_equal(mask,other)
    del other
    loc=(centre+.5)*2**(level-8)-np.rint(np.array(h[4:7])/h[3])
    start=loc.astype(int)
    np.testing.assert_array_equal(start,loc)
    windows=[]
    for mass in (1e8,1e9,1e10,1e11,1e12):
        R=float(refs[mass,'density','sphere']['R_Mpc_h'])/dx
        n=int(np.ceil(2*R))+1
        if np.any(start-n<0) or np.any(start+n>mask.shape[::-1]):
            print('outside box',level,mass,flush=True)
            continue
        sel=tuple(slice(i-n,i+n) for i in start)
        u=np.floor(abs(np.arange(2*n)+.5-n)).astype(int)**2
        inside=(u[:,None,None]+u[None,:,None]+u[None,None,:])<(2*R)**2
        if not np.all(mask.T[sel][inside]==1):
            print('incomplete mask',level,mass,flush=True)
            continue
        for steps in (4,8):
            one,e1=weights(R,n,steps)
            two,e2=weights(2*R,n,steps)
            assert max(abs(e1),abs(e2))<.005
            windows.append((mass,sel,steps,one,two,max(abs(e1),abs(e2))))
    del mask
    assert {v[0] for v in windows}>={1e8,1e9,1e10}
    for model in 'ql':
        means=np.zeros((len(windows),2,4))
        for j,key in enumerate(FIELDS):
            data,head=cube(root/model/'ics'/path.name/key)
            assert head[:8]==h[:8]
            for i,(_,sel,_,w1,w2,_) in enumerate(windows):
                val=data.T[sel]
                means[i,:,j]=[np.einsum('ijk,ijk->',w,val) for w in (w1,w2)]
            del data
        for i,(mass,sel,steps,_,_,err) in enumerate(windows):
            small,large=means[i]
            assert np.isfinite(means[i]).all()
            for name,vec in [('sphere',small),('difference',small-large)]:
                for field,val in [('density',vec[0]),('velocity',np.linalg.norm(vec[1:]))]:
                    rms=float(refs[mass,field,name]['rms_'+model])
                    rows.append([level,model,mass,steps,err,name,field,val,rms,val/rms])
    del windows
with open('apertures.csv','x') as f:
    writer=csv.writer(f)
    writer.writerow('level model mass_msun quadrature max_volume_error window field value ensemble_rms value_over_rms'.split())
    writer.writerows(rows)
