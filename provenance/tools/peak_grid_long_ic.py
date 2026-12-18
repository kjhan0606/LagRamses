"""Resample the same reversed long waves at the centres of two coarser periodic grids."""
import json
from pathlib import Path
import numpy as np
from scipy.io import FortranFile
from scipy.fft import fftn, ifftn

m = np.arange(-3,4)
modes = np.array(np.meshgrid(m,m,m,indexing="ij")).reshape(3,-1)
s = (modes**2).sum(0)
modes = modes[:,(s>0)&(s<16)]
assert modes.shape == (3,250)
index = tuple(modes)
def phase(n):
    return np.exp(1j*np.pi*modes.sum(0)/n)

def read(path,n):
    with FortranFile(path) as f:
        header=f.read_record(np.uint8)
        assert len(header)==48 and np.all(header[:12].view("<i4")==n)
        np.testing.assert_allclose(header[12:].view("<f4"),[100/.6736/n,0,0,0,.01,.0493017,.9506983,67.36,.0493017],rtol=2e-6)
        x=np.stack([f.read_reals("<f4").reshape(n,n) for _ in range(n)])
    assert np.isfinite(x).all() and path.stat().st_size==56+n*(4*n*n+8)
    return header,x

def project(coeff,n):
    block=np.zeros((n,n,n),complex)
    block[index]=coeff*phase(n)
    x=ifftn(block,norm="forward")
    assert abs(x.imag).max()<1e-12
    return x.real

for n in (64,128):
    Path(f"ic{n.bit_length()-1}").mkdir()
    p=np.arange(n)+.5
    expected=np.cos(2*np.pi*(p[:,None,None]-2*p[None,:,None]+p[None,None,:])/n)
    probe=np.zeros(250,complex)
    for sign in (-1,1):
        probe[np.all(modes.T==sign*np.array([1,-2,1]),axis=1)]=.5
    np.testing.assert_allclose(project(probe,n),expected,atol=1.e-13,rtol=0)

result={}
fields=["ic_deltab","ic_velbx","ic_velby","ic_velbz"]
for name in fields+["ic_pvar_00001","ic_pvar_00002","ic_pvar_00003"]:
    h,source=read(Path("original/ic8")/name,256)
    if name in fields:
        power=fftn(source.astype(float),norm="forward")
        coeff=power[index]/phase(256)
        power[index]=0
        leakage=np.linalg.norm(power)/np.linalg.norm(coeff)
        assert leakage<1e-7
        del power
    else:
        assert np.all(source==source.flat[0])
    for level in (6,7):
        n=2**level
        hdr=h.copy()
        hdr[:12].view("<i4")[:]=n
        hdr[12:16].view("<f4")[:]*=256//n
        y=project(coeff,n) if name in fields else np.full((n,)*3,source.flat[0])
        path=Path(f"ic{level}")/name
        with FortranFile(path,"w") as f:
            f.write_record(hdr)
            for plane in y:
                f.write_record(plane.astype("<f4"))
        checked,v=read(path,n)
        np.testing.assert_array_equal(hdr,checked)
        np.testing.assert_array_equal(v,y.astype("<f4"))
        if name in fields:
            if name=="ic_deltab":
                assert v.min()>-1 and abs(v.mean(dtype=float))<1.e-9
            ft=fftn(v.astype(float),norm="forward")
            err=np.linalg.norm(ft[index]/phase(n)-coeff)/np.linalg.norm(coeff)
            ft[index]=0
            outside=np.linalg.norm(ft)/np.linalg.norm(coeff)
            assert max(err,outside)<1.e-7
            result[str(path)]=dict(relative_error=err,leakage=outside,original_leakage=leakage)
print(json.dumps(result,indent=2,allow_nan=False))
