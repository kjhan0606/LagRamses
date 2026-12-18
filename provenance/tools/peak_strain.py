"""Mass-weighted local velocity gradients at frozen Eulerian positions."""
import json
import sys
from pathlib import Path
import numpy as np
from peak_gas_motion import read, norm2, project

def moments(x,v,m,H):
    # Fit v = A x + b with peculiar velocities and proper displacements.
    w=m/m.sum(axis=1,keepdims=True)
    def center(a):
        return a-(a*w[:,:,None]).sum(axis=1,keepdims=True)
    r=center(x)
    u=center(v)
    xt=(r*w[:,:,None]).transpose(0,2,1)
    cov=xt@r
    assert np.linalg.eigvalsh(cov).min()>0
    cross=xt@u
    a=np.linalg.solve(cov,cross)
    strain=.5*(a+a.transpose(0,2,1))
    lam=np.linalg.eigvalsh(strain)/H+1
    # Check against directly fitting physical velocities.
    full=np.linalg.solve(cov,xt@center(v+H*x))
    np.testing.assert_allclose(full,a+H*np.eye(3),rtol=1e-10,atol=1e-11)
    rr=np.trace(cov,axis1=1,axis2=2)
    inward=-np.trace(cross,axis1=1,axis2=2)/np.sqrt(rr)
    rate=1-inward/(np.sqrt(rr)*H)
    return np.column_stack([rate,lam,lam.mean(1),inward])

# A projected rigid rotation and a translation should leave the three rates unchanged.
x=np.indices((5,)*3).reshape(3,-1).T[None,:,:]-2.
u=x*np.array([-4.,-1.,2.])+np.cross(x,[3.,0.,1.])+9
test=moments(x,u,np.ones(x.shape[:2]),2.)
np.testing.assert_allclose(test[0,1:4],[-1,.5,2.],atol=1e-13)
np.testing.assert_allclose(test[0,[0,4]],.5,atol=1e-13)
if __name__ == "__main__":
    sites=dict(np.load('sites.npz',allow_pickle=False))
    assert {k:len(v) for k,v in sites.items()}==dict(l=13610,q=54,random=8192)
    np.testing.assert_array_equal(sites['l'][11234],[210,232,191])
    out={}
    for label in sys.argv[1:]:
        gas,dx,known=read(Path(label))
        np.testing.assert_array_equal(known,sites['q'])
        info=json.loads(Path(label,'summary.json').read_text())['saved']
        om=info['omega_m']
        H=info['h0']*np.sqrt(om/info['aexp']**3+1-om)/1000
        result=dict(H=H,dx=dx)
        for R in (2,4):
            off=np.indices((2*R+1,)*3).reshape(3,-1).T-R
            off=off[norm2(off)<R*R]
            kernel=(1-norm2(off)/R**2)**3
            for key,xyz in sites.items():
                rows=[]
                for first in range(0,len(xyz),256):
                    idx=(xyz[first:first+256,None,:]+off)%256
                    a=gas[tuple(np.moveaxis(idx,-1,0))]
                    v=a[...,1:]
                    mass=a[...,0]*kernel
                    x=np.broadcast_to(off*dx,v.shape)
                    t=moments(x,v,mass,H)
                    if first==0:
                        np.testing.assert_allclose(t[:,5],project(x,v,mass)[:,3],atol=1e-11)
                    rows.append(t)
                t=np.vstack(rows)
                assert np.isfinite(t).all()
                if R==4 and key=='l' and label in ('l','q'):
                    ref=json.loads(Path(label+'-reference.json').read_text())['4']
                    np.testing.assert_allclose(t[11234,[0,5]],[-ref['net_inward_speed']/ref['hubble_speed'],ref['inward_speed']],rtol=1e-10)
                name=f'{key}_{R}'
                np.save(label+'_'+name+'.npy',t,allow_pickle=False)
                result[name]=dict(n=len(t),n_inward=int(sum(t[:,0]<0)),n_compressive=int(sum(t[:,4]<0)),
                    axes=np.bincount((t[:,1:4]<0).sum(1),minlength=4).tolist(),
                    min_rate=t[:,0].min(),min_eigen=t[:,1].min(),median_rate=np.median(t[:,0]),
                    min_index=int(t[:,0].argmin()),max_index=int(t[:,0].argmax()))
        out[label]=result
        del gas
    print(json.dumps(out,indent=2,allow_nan=False))
