"""Separate translation from compression of a Gaussian aperture at z=99."""
import json
from pathlib import Path
import numpy as np
from scipy.io import FortranFile
from g434_matched_density import grafic_density
from ramses_snapshot_units import M_PER_KPC

sites=dict(np.load("sites.npz",allow_pickle=False))
ref=np.load("rates.npz",allow_pickle=False)
assert {k:len(x) for k,x in sites.items()}==dict(q=54,l=13610,random=8192)
# Gaussian sigma=1, truncation at four cells, then a centred derivative.
x=np.arange(-5,6)
w=np.where(abs(x)<=4,np.exp(-.5*x**2),0.)
w/=w.sum()
dw=(np.roll(w,1)-np.roll(w,-1))/2
offset=np.stack(np.meshgrid(x,x,x,indexing="ij"),axis=-1).reshape(-1,3)
a=w[offset+5]
g=a.prod(axis=1)
grad=np.column_stack([dw[offset[:,i]+5]*a[:,(i+1)%3]*a[:,(i+2)%3] for i in range(3)])
np.testing.assert_allclose(offset.T@grad,np.eye(3),atol=1e-14)
active=(g!=0)|(grad!=0).any(axis=1)
g,grad,offset=g[active],grad[active],offset[active]

def measure(coords,rho,vel):
    rows=[]
    for start in range(0,len(coords),512):
        idx=tuple(((coords[start:start+512,None,:]+offset)%256).transpose(2,0,1))
        mass=rho[idx]
        v=vel[idx]
        u=np.einsum('bn,bni,n->bi',mass,v,g)/(mass@g)[:,None]
        def div(j):
            return np.einsum('bni,ni->b',j,grad)
        fixed=-div(mass[:,:,None]*v)
        moving=-div(mass[:,:,None]*(v-u[:,None,:]))
        linear=-div(v)
        shift=np.sum((mass@grad)*u,axis=1)
        np.testing.assert_allclose(moving,fixed+shift,rtol=1e-10,atol=1e-12)
        rows.append(np.column_stack((fixed,moving,linear,shift)))
    return np.vstack(rows)

report={}
arrays={}
for m in 'ql':
    folder=Path('music')/m/'ics/level_008'
    d,h=grafic_density(folder/'ic_deltab')
    assert d.min()>-1
    with FortranFile(folder/'ic_deltab','r') as f:
        header=f.read_record(np.uint8)
    v=np.empty(d.shape+(3,))
    for i,c in enumerate('xyz'):
        with FortranFile(folder/('ic_velb'+c),'r') as f:
            np.testing.assert_array_equal(f.read_record(np.uint8),header)
            for z in range(256):
                v[:,:,z,i]=f.read_reals('<f4').reshape(256,256).T
    conv=365.25*86400*1e6/(h['aexp']*h['cell_mpc']*M_PER_KPC)
    for group,coords in sites.items():
        key=group+'_'+m
        values=measure(coords,1+d,v)*conv
        assert np.isfinite(values).all()
        fixed,moving,linear,shift=values.T
        np.testing.assert_allclose(fixed,ref[group+'_full_'+m+'_rate'],rtol=1e-9,atol=1e-17)
        if group=='q':
            boosted=measure(coords,1+d,v+[100.,-27.,53.])*conv
            np.testing.assert_allclose(boosted[:,1:3],values[:,1:3],rtol=1e-8,atol=1e-16)
        arrays[key]=values
        report[key]=dict(n=len(coords),positive_fixed=int(sum(fixed>0)),positive_moving=int(sum(moving>0)),
            fixed_to_moving_flips=int(sum(fixed*moving<0)),moving_to_linear_flips=int(sum(moving*linear<0)),
            translation_rms_over_fixed=float(np.linalg.norm(shift)/np.linalg.norm(fixed)))
for k in sites:
    report[k+'_opposite']=[int(sum(arrays[k+'_q'][:,i]*arrays[k+'_l'][:,i]<0)) for i in range(3)]
np.savez_compressed('motion.npz',**arrays)
print(json.dumps(report,indent=2,allow_nan=False))
