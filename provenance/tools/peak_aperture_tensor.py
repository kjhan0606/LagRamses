"""Resolve the trace and traceless response in the same weighted gas apertures."""
import json
from pathlib import Path
import numpy as np
import h5py
from peak_common_increment import load_leaves, physical_units, M_PER_KPC


def split(t):
    sym=(t+t.transpose(0,2,1))/2
    iso=t.trace(axis1=1,axis2=2)[:,None,None]*np.eye(3)/3
    parts=[iso,sym-iso,t-sym]
    np.testing.assert_allclose(sum((u*u).sum((1,2)) for u in parts),(t*t).sum((1,2)),atol=0,rtol=1.e-12)
    return dict(full=t,trace_part=iso,shear=parts[1],antisymmetric=parts[2])


def window(r):
    ix=np.indices((2*r+5,)*3).reshape(3,-1).T-r-2
    x=ix+.5
    b=np.maximum(0,1-(x*x).sum(1)/r**2)
    analytic=-6*x*b[:,None]**2/r**2
    w=(b**3).reshape((2*r+5,)*3)
    centred=np.stack([(.5*(np.roll(w,-1,i)-np.roll(w,1,i))).ravel() for i in range(3)],axis=1)
    grad=np.hstack([analytic,centred])/(np.pi*r*r)
    # A linear force field plus a constant must recover the input tensor
    # up to a scalar independent of the orientation.
    A=np.array([[2.,1.,0.],[1.,3.,.5],[0.,.5,-1.]])
    for g in (analytic,centred):
        np.testing.assert_allclose((x@A.T+11).T@g,A*(x[:,0]@g[:,0]),rtol=1e-11,atol=1e-9)
    use=(grad!=0).any(1)
    return ix[use],grad[use]


def read(label):
    path=Path(label,'output_00001/data_00001.h5')
    f,m,origin,a=load_leaves('q',path)
    with h5py.File(path) as h:
        def attr(k):
            return np.asarray(h['header'].attrs[k]).item()
        units=physical_units(path,a,attr('boxlen_ini'),attr('h0'),attr('omega_m'))
    scale=units.box_kpc*M_PER_KPC/units.time_seconds**2
    t=np.loadtxt(label+'.tsv')
    assert t.shape==(686,7) and len(np.unique(t[:,:4],axis=0))==686
    out={}
    for r in (8,16):
        ix,grad=window(r)
        rows=t[t[:,3]==r]
        assert len(rows)==343
        blocks=[]
        for c in rows[:,:3].astype(int):
            idx=ix+c+8224-origin
            assert (idx>=0).all() and (idx<m.shape).all()
            y=f[(slice(None),)+tuple(idx.T)]
            assert np.isfinite(y).all()
            blocks.append((y-y.mean(axis=1,keepdims=True))@grad*scale)
        b=np.stack(blocks)
        out[r]=rows[:,:3],b
        for k in range(2):
            np.testing.assert_allclose(b[:,:,3*k:3*k+3].trace(axis1=1,axis2=2),rows[:,5+k],atol=0,rtol=1e-9)
    return out


q,n=map(read,'qn')
report={}
record=[]
for r in (8,16):
    np.testing.assert_array_equal(q[r][0],n[r][0])
    summary=report[r]={}
    for i,name in enumerate(('analytic','centred')):
        a,b=[split(v[r][1][:,:,3*i:3*i+3]) for v in (q,n)]
        stats=summary[name]={}
        def rms(x):
            return np.sqrt(np.mean((x*x).sum(axis=(1,2))))
        for key in a:
            u,v=a[key],b[key]
            entry=stats[key]=dict(q_fraction=rms(u)**2/rms(a['full'])**2,n_fraction=rms(v)**2/rms(b['full'])**2)
            if key!='antisymmetric':
                entry.update(q_over_n=rms(u)/rms(v),cosine=np.vdot(u,v)/np.linalg.norm(u)/np.linalg.norm(v),
                             percentiles=np.percentile(np.linalg.norm(u,axis=(1,2))/np.linalg.norm(v,axis=(1,2)),[10,50,90]).tolist())
        for u in a,b:
            assert (u['trace_part'][:,0,0]>0).all()
    record.append(np.column_stack([q[r][0],np.full(343,r),q[r][1].reshape(343,-1),n[r][1].reshape(343,-1)]))
np.savetxt('tensor.tsv',np.vstack(record),delimiter='\t',header='x y z R '+' '.join(f'{m}_{i}_{g}_{j}' for m in 'qn' for i in 'xyz' for g in ['analytic','centred'] for j in 'xyz'))
print(json.dumps(report,indent=2,allow_nan=False))
