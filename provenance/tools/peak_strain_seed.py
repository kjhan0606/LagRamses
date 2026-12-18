"""Project the early QUMOND minus LCDM velocity gradient onto the initial peculiar flow."""
import csv
import struct
import sys
from pathlib import Path

import numpy as np

from peak_zoom_strain import A, DX, gradient, read, restrict


def initial(model, level):
    fields = []
    factor = 2**(level-13)
    for axis in "xyz":
        path = Path(f"{model}{level}/ic{level}/ic_velb{axis}")
        with path.open("rb") as f:
            start,nx,ny,nz,dx,x,y,z,a,om,ol,h0,ob,end = struct.unpack("<i3i9fi", f.read(56))
        assert start == end == 48 and min(nx,ny,nz)>0
        matter = .315 if model=="l" else .0493017
        np.testing.assert_allclose([a,om,ol,h0,ob,dx],[.01,matter,1-matter,67.36,.0493017,100/.6736/2**level],
                                   rtol=2e-6, atol=0)
        pos=np.array([x,y,z])/dx
        origin=np.rint(pos).astype(int)
        np.testing.assert_allclose(origin,pos,atol=.001,rtol=0)
        size=nx*ny*4
        assert path.stat().st_size==56+(size+8)*nz
        raw=np.memmap(path,dtype="u1",mode="r")
        markers=np.ndarray((nz,2),dtype="<i4",buffer=raw,offset=56,strides=(size+8,size+4))
        assert np.all(markers==size)
        data=np.ndarray((nz,ny,nx),dtype="<f4",buffer=raw,offset=60,strides=(size+8,nx*4,4)).T
        low,high=4064*factor-origin,4160*factor-origin
        assert min(low)>=0 and np.all(high<=data.shape)
        fields.append(data[tuple(slice(i,j) for i,j in zip(low,high,strict=True))].astype(float))
    v=np.stack(fields)
    assert np.isfinite(v).all()
    return v if level==13 else restrict(v)


def project(seed, total):
    # Project onto the final contrast. Contributions add as signed vectors.
    norm=np.linalg.norm(total)
    rest=total-seed
    assert norm>0
    coeff=np.vdot(seed,total)/norm**2
    np.testing.assert_allclose(coeff+np.vdot(rest,total)/norm**2,1,atol=1e-12,rtol=0)
    return [np.linalg.norm(seed)/norm,coeff,np.linalg.norm(rest)/norm,
            np.vdot(seed,total)/(norm*np.linalg.norm(seed)),norm/np.sqrt(total.shape[-1])]


if __name__ == "__main__":
    sample=np.array([[[1.,0.]],[[0.,1.]]])
    np.testing.assert_allclose(project(sample,2*sample),[.5,.5,.5,1.,2.])
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("level,width,span_pc,component,seed_ratio,signed_projection,remainder_ratio,cosine,rms_kms_kpc".split(","))
    for level in (13,14):
        seed=(initial("q",level)-initial("l",level))*(.01/A)
        total=(read("q",level,"velocity")-read("l",level,"velocity"))/1000
        for width in (40,80):
            for h in (1,2,4):
                s,t=[gradient(v,h,width,DX) for v in (seed,total)]
                for label in ("full","residual"):
                    if label=="residual":
                        s,t=[x-x.mean(axis=2,keepdims=True) for x in (s,t)]
                    writer.writerow([level,width,round(2000*h*DX,2),label,*project(s,t)])
