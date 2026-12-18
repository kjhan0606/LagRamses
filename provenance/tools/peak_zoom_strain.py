"""Split the peculiar velocity gradient into isotropic, shear and antisymmetric terms."""
import json
import sys

import numpy as np
from peak_cut13_compare import read, restrict

A = .01007596192292711
DX = A*100000/.6736/8192  # proper kpc per L13 cell


def gradient(v, h, width, dx):
    start = (v.shape[1]-width)//2
    assert start >= h and v.shape == (3,)+(width+2*start,)*3
    def block(axis, shift):
        sl = [slice(start, start+width)]*3
        sl[axis] = slice(start+shift, start+shift+width)
        return v[(slice(None), *sl)]
    return np.stack([(block(i,h)-block(i,-h))/(2*h*dx) for i in range(3)],axis=1).reshape(3,3,-1)


def split(j):
    trace = np.trace(j,axis1=0,axis2=1)
    bulk = np.eye(3)[:,:,None]*(trace/3)
    shear = .5*(j+j.swapaxes(0,1))-bulk
    spin = .5*(j-j.swapaxes(0,1))
    energies = np.array([np.vdot(t,t) for t in (bulk,shear,spin)])
    np.testing.assert_allclose(energies.sum(),np.vdot(j,j),rtol=2e-13,atol=0)
    return np.array([bulk,shear,spin]), dict(
        mean_divergence=float(trace.mean()), contracting_fraction=float(np.mean(trace<0)),
        rms_gradient=float(np.sqrt(energies.sum()/len(trace))),
        squared_norm_fractions=(energies/energies.sum()).tolist())


def controls():
    u = np.indices((32,)*3,dtype=float)+.5
    for i, mat in enumerate((-np.eye(3), np.diag([1.,0.,-1.]), np.array([[0,-1,0],[1,0,0],[0,0,0]]))):
        v = np.einsum("ij,jxyz->ixyz",mat,u)+50
        for h in (1,2,4):
            j = gradient(restrict(v),h,8,2)
            np.testing.assert_array_equal(j,np.broadcast_to(mat[:,:,None],j.shape))
            _, row = split(j)
            np.testing.assert_array_equal(row["squared_norm_fractions"],np.eye(3)[i])
            assert row["contracting_fraction"] == (i==0)


def compare(c,f):
    x,a = split(c)
    y,b = split(f)
    den = np.linalg.norm(f)
    return dict(L13=a, restricted_L14=b, relative_l2=float(np.linalg.norm(c-f)/den),
                component_errors_over_total=[float(np.linalg.norm(u-v)/den) for u,v in zip(x,y,strict=True)],
                opposite_divergence=float(np.mean(np.trace(c,axis1=0,axis2=1)*np.trace(f,axis1=0,axis2=1)<0)))


def measure():
    v = {(branch,l):read(branch,l,"velocity")/1000 for branch in "qnl" for l in (13,14)}
    out = dict(a=A, dx_kpc=DX, units="km/s/kpc", components=["isotropic","shear","antisymmetric"], rows={})
    for width in (40,80):
        for h in (1,2,4):
            rows = out["rows"][f"{width}_{h}"] = {}
            for label in ("q","n","l","qn","ql"):
                c,f = [gradient(v[label[0],l] if len(label)==1 else v[label[0],l]-v[label[1],l],h,width,DX)
                       for l in (13,14)]
                rows[label] = dict(full=compare(c,f), residual=compare(c-c.mean(2,keepdims=True),f-f.mean(2,keepdims=True)))
    return out


if __name__=="__main__":
    controls()
    assert sys.argv[1] in ("test","pair")
    print(json.dumps(measure() if sys.argv[1]=="pair" else dict(controls=True), indent=2, allow_nan=False))
