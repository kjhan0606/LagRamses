"""Rotating synthetic lines in paired off-source DDO 133 noise apertures."""
import sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates
from ddo133_sidebands import inspect, tracer

folder=Path(sys.argv[1])
meta=inspect(folder)
v=np.array(meta["velocity_kms"])[19:84]-331
theta=np.arange(256)*np.pi/128
basis=np.stack([np.ones_like(theta)]+[f(m*theta) for m in (1,3,5) for f in (np.cos,np.sin)],axis=1)
pa=np.deg2rad(20)
inc=np.deg2rad(38.9)
x,y=np.cos(theta),np.sin(theta)*np.cos(inc)
r=np.arange(110,166,11)[:,None]/1.5
offsets=np.stack([r*(x*np.cos(pa)-y*np.sin(pa)),-r*(x*np.sin(pa)+y*np.cos(pa))])
centers=np.stack(np.meshgrid(np.arange(120,201,16),np.arange(120,201,16))).reshape(2,-1)
coords=offsets[:,None]+centers[:,:,None,None]
if coords.min()<0 or coords.max()>=319:
    raise ValueError("Aperture outside corner")

def noise(path):
    # Read only four separate 320-pixel squares. The nearest pixel to the
    # header centre is over 400 arcsec away. Never extract central spectra.
    with fits.open(path,memmap=True) as hdul:
        for i in (0,704):
            for j in (0,704):
                block=hdul[0].data[0,19:84,i:i+320,j:j+320]
                if not np.isfinite(block).all():
                    raise ValueError("Invalid corner")
                yield np.stack([map_coordinates(z,coords,order=1) for z in block],axis=-1)

def line(c,f):
    dv=v-(c@basis.T)[...,None]
    p=f[...,None]*np.exp(-dv**2/128)/(8*np.sqrt(2*np.pi))
    return p,p*dv/64

def fit(data,f,start):
    c=np.broadcast_to(start,(len(data),6,7)).copy()
    for it in range(18):
        pred,J=line(c,f)
        norm=np.sum(J*J,axis=-1)
        grad=np.sum(J*(data-pred),axis=-1)
        gram=basis.T@(norm[...,None]*basis)
        step=np.linalg.solve(gram,(grad@basis)[...,None])[...,0]
        c+=step
        if np.max(abs(step))<1e-6:
            if not np.isfinite(c).all():
                raise ValueError("Invalid fit")
            return c
    raise ValueError(("Unconverged fit",np.max(abs(step))))

profiles={"static":np.zeros(6)}
with np.load("speeds.npz") as z:
    for name,k in (("qumond",0),("nfw",5),("dc14",14)):
        profiles[name]=np.sin(inc)*z["0_extended_robust_fine_assigned"][0,0,k]
if __name__=="__main__":
    out={}
    for mode,record in zip(("NA","R"),meta["files"],strict=True):
        image,center=tracer(mode,folder)
        f=map_coordinates(image,offsets+np.array(center)[:,None,None],order=1)
        pieces=list(noise(folder/"noise_cubes"/record["file"]))
        print(mode,"corner rms mJy",[float(p.std()*1000) for p in pieces],flush=True)
        for name,speed in profiles.items():
            truth=np.zeros((6,7))
            truth[:,1]=speed
            truth[:,3]=1.
            truth[:,6]=-.5
            initial=np.zeros_like(truth)
            initial[:,1]=0 if name=="static" else 25
            signal=line(truth,f)[0]
            np.testing.assert_allclose(fit(signal[None],f,initial)[0],truth,atol=1e-7,rtol=0)
            errors=np.concatenate([fit(chunk+signal,f,initial)-truth for a in pieces for chunk in np.split(a,6)])
            out[name+"_truth"]=truth
            out[name+"_"+mode]=errors
            scale=errors.std(axis=0,ddof=1)
            print(mode,name,"los",speed,"median sigma3",np.median(scale[:,3:5]),"outer",scale[-1,3:5],
                  "max abs mean3",abs(errors.mean(axis=0)[:,3:5]).max(),flush=True)
    for name in profiles:
        a,b=[out[name+"_"+m][:,:,3:5].reshape(144,12) for m in ("NA","R")]
        print(name,"paired median correlation",np.median(np.diag(np.corrcoef(a.T,b.T)[:12,12:])))
    np.savez_compressed("trials.npz",**out)
