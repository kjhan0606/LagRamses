"""How strongly does CIC grid origin affect the CDM mass contrast at fixed particle positions?"""
from pathlib import Path
import json
import h5py
import numpy as np
from scipy.spatial import cKDTree
from ramses_snapshot_units import physical_units,M_PER_KPC

centres=(np.indices((7,)*3).reshape(3,-1).T-3)*16
N=16384
radii=(2,4,8,16)
bits=np.indices((2,)*3).reshape(3,-1).T


def read(branch="l",level=14,*,epoch=.01007596192292711):
    path=Path(branch,'output_00001/data_00001.h5')
    with h5py.File(path) as h:
        def attr(k):
            return np.asarray(h['header'].attrs[k]).item()
        a,box,h0,om,ob=[attr(k) for k in ('aexp','boxlen_ini','h0','omega_m','omega_b')]
        np.testing.assert_allclose([a,box,h0,om,ob],[epoch,100,67.36,.315,.0493017],rtol=1e-7,atol=0)
        u=physical_units(path,a,box,h0,om)
        factor=1.5*om*a*u.box_kpc*M_PER_KPC/u.time_seconds**2/N
        particles=h['particles']
        count=len(particles['mass'])
        assert count=={13:21468336,14:49970817}[level]
        selected=[]
        total=0.
        for i in range(0,count,200000):
            sl=slice(i,i+200000)
            m=particles['mass'][sl].astype(float)
            assert (particles['ptypep'][sl]==0).all() and (m>0).all()
            total+=m.sum()
            x=np.column_stack([particles[f'x_{j}'][sl] for j in (1,2,3)]).astype(float)*N-8224
            keep=(abs(x)<=68).all(1)
            if keep.any():
                selected.append(np.column_stack([x[keep],m[keep]*N**3]))
        p=np.vstack(selected)
        np.testing.assert_allclose(total,1-ob/om,rtol=1e-6)
        np.testing.assert_allclose(p[:,3],total*8**(14-level),rtol=1e-6)
    return p[:,:3],p[:,3]/total,total*factor


def deposit(x,m,h,offset):
    side=int(144/h)
    z=x/h+side//2-offset
    idx=np.floor(z).astype(np.int32)
    t=z-idx
    assert idx.min()>=0 and idx.max()+1<side
    base=(idx[:,0]*side+idx[:,1])*side+idx[:,2]
    g=np.zeros(side**3)
    for i,j,k in bits:
        w=m.copy()
        for axis,bit in enumerate((i,j,k)):
            w*=t[:,axis] if bit else 1-t[:,axis]
        np.add.at(g,base+(i*side+j)*side+k,w)
    np.testing.assert_allclose(g.sum(),m.sum(),rtol=1e-12,atol=0)
    return g.reshape((side,)*3)


def sample(g,h,offset,r):
    n=int(r/h)
    ix=np.indices((2*n+1,)*3).reshape(3,-1).T-n
    w=np.maximum(0,1-(((ix+offset)/n)**2).sum(1))**3
    assert w.sum()>0
    # Cell mass minus the mean mass h^3. Normalize with the same
    # continuous window volume as the direct particle reference.
    return np.array([
        w@(g[tuple((ix+c+len(g)//2).T)]-h**3) for c in (centres/h).astype(int)])/(64*np.pi*r**3/315)


def direct(x,m,r,tree):
    return np.array([np.maximum(0,1-(((x[ii]-c)/r)**2).sum(1))**3 @ m[ii]
                     for c,ii in zip(centres,tree.query_ball_point(centres,r))])/(64*np.pi*r**3/315)-1


def run():
    x,m,factor=read()
    tree=cKDTree(x)
    ref={r:direct(x,m,r,tree) for r in radii}
    archive=np.loadtxt('paired.tsv')
    report={}
    for h in (.5,1.,2.):
        data={r:[] for r in radii if r>=2*h}
        for offset in bits*.5:
            g=deposit(x,m,h,offset)
            for r in data:
                data[r].append(sample(g,h,offset,r))
            del g
        out=report[str(h)]={}
        for r,values in data.items():
            a=ref[r]
            b=np.stack(values)
            if h==1 and r>=8:
                rows=archive[archive[:,3]==r]
                np.testing.assert_array_equal(rows[:,:3],centres)
                norm=factor*64*r/315
                np.testing.assert_allclose(np.stack([a,b[-1]])*norm,rows[:,5:7].T-rows[:,4],rtol=1e-7,atol=1e-24)
            assert np.isfinite(b).all() and a.std()>0
            out[r]=dict(direct_std=a.std(),phase_rms=np.sqrt(np.mean(b.var(axis=0)))/a.std(),
                        native_offset_error=(b[-1]-a).std()/a.std(),
                        phase_mean_error=(b.mean(axis=0)-a).std()/a.std(),
                        error_max=max((v-a).std()/a.std() for v in b))
    return dict(particles=len(x),results=report)


if __name__=="__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
