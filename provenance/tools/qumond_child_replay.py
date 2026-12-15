"""Replay actual failed remap octets through a Fortran Euler limiter."""
import ctypes
import json
import numpy as np

lib=ctypes.CDLL("./limit.so")
limit=lib.qumond_child_limit_
ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags="F_CONTIGUOUS")
limit.argtypes=[ptr,ptr,ctypes.POINTER(ctypes.c_double),ctypes.POINTER(ctypes.c_int)]
limit.restype=None


def apply(parent,child,expected=True):
    p=np.asfortranarray(parent[:5].copy())
    x=np.asfortranarray(child[:,:5].copy())
    t,ok=ctypes.c_double(),ctypes.c_int()
    limit(p,x,ctypes.byref(t),ctypes.byref(ok))
    if bool(ok.value)!=expected:
        raise ArithmeticError("Unexpected limiter status")
    np.testing.assert_array_equal(x[:,0],child[:,0])
    if not expected or t.value==1:
        np.testing.assert_array_equal(x,child[:,:5])
    return np.column_stack((x,child[:,5:])),t.value


def read(side):
    rows=np.loadtxt(f"gas_regrid_00002_{side}.tsv")
    table={tuple(map(int,x[:4])):x[4:] for x in rows}
    if len(table)!=len(rows) or rows.shape[1]!=22 or not np.isfinite(rows).all():
        raise ValueError("Invalid leaf table")
    return table


def internal(x):
    return x[:,4]-.5*np.sum(x[:,1:4]**2,axis=1)/x[:,0]


before,after=read("before"),read("after")
groups={}
for key,x in after.items():
    if key in before:
        np.testing.assert_array_equal(x,before[key])
    else:
        lev,*ijk=key
        parent=(lev-1,*(i//2 for i in ijk))
        groups.setdefault(parent,[]).append(x)
if set(groups)!=before.keys()-after.keys() or len(groups)!=23:
    raise ValueError("Unexpected topology")
out=[]
for key,values in sorted(groups.items()):
    p=before[key]
    x=np.stack(values)
    if x.shape!=(8,18):
        raise ValueError("Missing child")
    y,t=apply(p,x)
    base=x[:,0,None]*p[1:5]/p[0]
    np.testing.assert_allclose(y[:,1:5],(1-t)*base+t*x[:,1:5],rtol=1e-13,atol=1e-25)
    np.testing.assert_array_equal(x[:,5:],y[:,5:])
    scale=np.maximum(np.max(abs(x),axis=0),abs(p))
    drift=abs(y.mean(0)-p)/np.where(scale>0,scale,1.)
    if max(drift)>1e-13 or min(internal(y))<=0 or not 0<=t<=1:
        raise ArithmeticError("Invalid corrected state")
    z,t2=apply(p,y)
    np.testing.assert_array_equal(y,z)
    if t2!=1:
        raise ArithmeticError("Repeated limiting")
    out.append(dict(parent=key,theta=t,bad=int(sum(internal(x)<=0)),
                    min_before=min(internal(x)),min_after=min(internal(y)),max_drift=max(drift)))
bad=x.copy()
bad[0,0]=0
apply(p,bad,False)
bad=x.copy()
bad[0,4]*=2
apply(p,bad,False)
if sum(v["bad"] for v in out)!=39:
    raise ValueError("Wrong failure population")
print(json.dumps(dict(before=len(before),after=len(after),groups=len(out),
    limited=sum(v["theta"]<1 for v in out),min_theta=min(v["theta"] for v in out),
    min_after=min(v["min_after"] for v in out),max_drift=max(v["max_drift"] for v in out),
    octets=out),indent=2,allow_nan=False))
