"""Reverse or isolate modes longer than 25 Mpc/h in the 100 Mpc/h baryonic input."""
from pathlib import Path
import json, sys

mode = sys.argv[1] if len(sys.argv)>1 else "flip"
assert mode in ("flip","long","minuslong")
import numpy as np
from scipy.io import FortranFile
from scipy.fft import rfftn,irfftn

n=256
k=np.rint(np.fft.fftfreq(n)*n).astype(int)
s=k[:,None,None]**2+k[None,:,None]**2+np.arange(129)**2
low=(s>0)&(s<16)
weight=np.broadcast_to(np.where(np.arange(129)%128==0,1,2),s.shape)
assert weight[low].sum()==250

def read(p):
    with FortranFile(p,"r",header_dtype="<u4") as f:
        header=f.read_record(np.uint8)
        assert header.size==48 and tuple(header[:12].view("<i4"))==(n,n,n)
        np.testing.assert_allclose(header[12:].view("<f4"),[100/.6736/n,0,0,0,.01,.0493017,.9506983,67.36,.0493017],rtol=2e-6)
        v=np.stack([f.read_reals("<f4").reshape(n,n) for _ in range(n)]).astype(float)
    assert np.isfinite(v).all() and p.stat().st_size==56+n*(4*n*n+8)
    return header,v

def norm(z,m):
    return np.sqrt(np.sum(weight[m]*abs(z[m])**2))/n**3

report={}
folder=Path("ic8")
folder.mkdir()
for field in ("ic_deltab","ic_velbx","ic_velby","ic_velbz"):
    h,x=read(Path("original")/field)
    ft=rfftn(x)
    if mode == "flip":
        target=np.where(low,-ft,ft)
    else:
        target=np.where(low,ft if mode=="long" else -ft,0)
    exact=irfftn(target)
    p=folder/field
    with FortranFile(p,"w",header_dtype="<u4") as f:
        f.write_record(h)
        for v in exact:
            f.write_record(v.astype("<f4"))
    header,y=read(p)
    np.testing.assert_array_equal(h,header)
    np.testing.assert_array_equal(exact.astype("<f4"),y)
    if field=="ic_deltab":
        assert y.min()>-1 and abs(y.mean())<1e-9
    gy=rfftn(y)
    diff=gy-target
    err=np.sqrt(np.mean((exact-y)**2))
    np.testing.assert_allclose(norm(diff,s>=0),err,rtol=1e-7,atol=0)
    assert err<6e-8*x.std()
    assert abs(y.std()/norm(target,s>0)-1)<1e-7
    row=report[field]=dict(mode=mode,mean=y.mean(),minimum=y.min(),maximum=y.max(),rms_rounding=err)
    for name,mask in (("long",low),("short",s>=16),("target",(s>=16)&(s<64))):
        row[name]=dict(initial_rms=norm(ft,mask),fractional_error=norm(diff,mask)/norm(ft,mask))
    assert row["long"]["fractional_error"]<1e-7 and row["short"]["fractional_error"]<1e-5
    assert row["target"]["fractional_error"]<1e-6
    if mode!="flip":
        row["leakage"]=norm(gy,s>=16)/norm(gy,low)
        assert row["leakage"] < 6e-8
print(json.dumps(report,indent=2,allow_nan=False))
