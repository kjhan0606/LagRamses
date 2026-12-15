"""Compare initial accelerations on matched Lagrangian blocks at three scales."""
from pathlib import Path
import sys
import numpy as np
from g480_force import read
from rar_dwarf_rank import write


def restrict(a, level):
    # Child labels increase fastest along x, then y and z.
    q = 2**(level-8)
    r = 4//q
    return a.reshape(-1,q,r,q,r,q,r,3).mean(axis=(2,4,6)).reshape(-1,q**3,3)


def vector(x, y, same_units=True):
    x,y = x.reshape(-1,3),y.reshape(-1,3)
    assert x.shape==y.shape and np.isfinite(x).all() and np.isfinite(y).all()
    a,b = x-x.mean(axis=0),y-y.mean(axis=0)
    power = np.sum(a*a)
    gain = np.sum(a*b)/power
    corr = np.sum(a*b)/np.sqrt(power*np.sum(b*b))
    residual = np.sum((b-gain*a)**2)/power
    fit = np.linalg.norm(b-gain*a)/np.linalg.norm(b)
    np.testing.assert_allclose(fit**2+corr**2,1,atol=1.e-12,rtol=0)
    if not same_units:
        return dict(alignment=corr,gain=gain,fitted_fractional_rms=fit,
                    internal_relative_rms=None,after_gain=None,bulk_change=None)
    bulk = (y-x).mean(axis=0)
    rel2 = np.sum((b-a)**2)/power
    bulk2 = len(a)*(bulk@bulk)/power
    np.testing.assert_allclose(rel2,(gain-1)**2+residual,rtol=1.e-10,atol=1.e-18)
    np.testing.assert_allclose(rel2+bulk2,np.sum((y-x)**2)/power,rtol=1.e-10,atol=1.e-18)
    return dict(alignment=corr,gain=gain,fitted_fractional_rms=fit,internal_relative_rms=np.sqrt(rel2),
                after_gain=np.sqrt(residual),bulk_change=np.sqrt(bulk2))


def shear(x):
    # Least-squares linear gradient on a 4^3 uniform Lagrangian lattice.
    xyz = np.indices((4,4,4))[::-1].reshape(3,-1).T-1.5
    d = np.einsum('pnc,nd->pcd',x-x.mean(axis=1,keepdims=True),xyz)/80
    s = .5*(d+d.transpose(0,2,1))
    return s-np.eye(3)[None]*np.trace(s,axis1=1,axis2=2)[:,None,None]/3


def tensors(a,b,same_units=True):
    norm = np.sum(a*a)
    gain = np.sum(a*b)/norm
    corr = np.sum(a*b)/np.sqrt(norm*np.sum(b*b))
    residual = np.linalg.norm(b-gain*a)
    fit = residual/np.linalg.norm(b)
    np.testing.assert_allclose(fit**2+corr**2,1,atol=1.e-12,rtol=0)
    return dict(alignment=corr,gain=gain,fitted_fractional_rms=fit,
                relative_rms=np.linalg.norm(a-b)/np.sqrt(norm) if same_units else None,
                after_gain=residual/np.sqrt(norm) if same_units else None)


def analytic():
    z,y,x = np.indices((4,4,4),dtype=float)
    pos = np.stack([x,y,z],axis=-1).reshape(1,64,3)-1.5
    sym = np.array([[1.,2.,-3.],[2.,3.,5.],[-3.,5.,-4.]])
    spin = np.array([[0.,-2.,1.],[2.,0.,3.],[-1.,-3.,0.]])
    f = pos@(sym + 7*np.eye(3) + spin).T + [50,22,-2]
    np.testing.assert_allclose(shear(f)[0],sym,atol=1.e-13)
    np.testing.assert_allclose(restrict(pos,9)[0,1],[1,-1,-1])
    np.testing.assert_allclose(restrict(f,8)[0,0],[50,22,-2])
    values = vector(f,2*f+[3,-2,1])
    np.testing.assert_allclose([values[k] for k in ('alignment','gain','internal_relative_rms','after_gain')],
                               [1,2,1,0],atol=1.e-13)
    assert tensors(shear(f),-shear(f))['alignment']==-1
    assert vector(f,2*f,False)['internal_relative_rms'] is None
    assert tensors(shear(f),2*shear(f),False)['fitted_fractional_rms']==0


def run(members,low,high=None):
    with np.load(members) as f:
        v,i = f['virial_votes'],f['inner_votes']
    regions = dict(full=v>=0,virial_all=v==5,virial_any=v>0,inner_any=i>0,outside=v==0)
    a = read(low,11)
    b = read(high,12) if high else a
    vectors,gradients = [],[]
    pairs = [('velocity11_to_force11',a[:,:,7:],a[:,:,3:6])]
    if high:
        pairs.extend([('velocity12_to_force12',b[:,:,7:],b[:,:,3:6]),
                      ('force11_to_force12',a[:,:,3:6],b[:,:,3:6]),
                      ('velocity11_to_velocity12',a[:,:,7:],b[:,:,7:])])
    for label,x,y in pairs:
        same_units = '_to_force' not in label or label.startswith('force')
        sx,sy = shear(x),shear(y)
        for region,take in regions.items():
            gradients.append(dict(pair=label,region=region,parents=take.sum(),**tensors(sx[take],sy[take],same_units)))
        for lev in (8,9,10):
            xx,yy = restrict(x,lev),restrict(y,lev)
            for region,take in regions.items():
                vectors.append(dict(pair=label,region=region,level=lev,**vector(xx[take],yy[take],same_units)))
    write(Path('vectors.csv'),vectors)
    write(Path('shear.csv'),gradients)


if __name__=='__main__':
    analytic()
    if sys.argv[1:]!=['--test']:
        run(*map(Path,sys.argv[1:]))
