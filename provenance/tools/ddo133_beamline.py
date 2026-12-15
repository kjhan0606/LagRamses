"""Mix spectral lines from a common HI tracer using the two DDO 133 beams."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
from ddo133_rotline import (folder,meta,v,profiles,noise,fit,tracer,offsets,inc,pa)

def cov(record):
    major,minor,angle=record["beam_deg"]
    t=np.deg2rad(angle)
    axes=np.array([[np.cos(t),-np.sin(t)],[-np.sin(t),-np.cos(t)]])
    return (axes*(np.array([major,minor])*3600/1.5)**2)@axes.T/(8*np.log(2))

# Pixel axes north and west. A common positive robust tracer fixes relative
# spectral weights. Each observed moment-zero map sets the output integral.
image,center=tracer("R",folder)
pixels=np.argwhere(image>0)
points=pixels-np.array(center)
flux=image[tuple(pixels.T)]
def transfer(C):
    transform=np.linalg.inv(np.linalg.cholesky(C)).T
    targets=offsets.reshape(2,-1).T
    kernel=cKDTree(targets@transform).sparse_distance_matrix(
        cKDTree(points@transform),5,output_type="coo_matrix")
    kernel.data=np.exp(-kernel.data**2/2)*flux[kernel.col]
    W=kernel.tocsr()
    norm=np.asarray(W.sum(axis=1)).ravel()
    if norm.min()<=0:
        raise ValueError("Empty beam")
    W.data/=np.repeat(norm,np.diff(W.indptr))
    np.testing.assert_allclose(W@np.ones(len(points)),1,atol=1e-12,rtol=0)
    used=np.unique(W.indices)
    n,w=points[used].T
    x=n*np.cos(pa)-w*np.sin(pa)
    y=(-n*np.sin(pa)-w*np.cos(pa))/np.cos(inc)
    return W[:,used],np.hypot(x,y)*1.5,np.arctan2(y,x)

models=["qumond","nfw","dc14"]
with np.load("modes.npz") as archive:
    third=archive["1_extended_robust_fine_"][[1,3,4,5]][:,[0,5,14]]
np.testing.assert_allclose(np.linalg.norm(third[1,0]-third[1,1:],axis=1),
                           [1.2497708935215965,1.0925274240181722],atol=1e-10,rtol=0)
rings=np.arange(110,166,11)
start=np.zeros((6,7))
start[:,1]=25
out={"third":third}
def spectra(k,h,W,r,t,f):
    speed=np.interp(r,rings,profiles[models[k]])*np.cos(t)
    if h>=0:
        for component,angular in zip(third[h,k].reshape(2,6),(np.cos,np.sin)):
            speed+=np.interp(r,rings,component)*angular(3*t)
    return mix_spectra(speed,W,f)

def mix_spectra(speed,W,f):
    profiles_in=np.exp(-(v-speed[:,None])**2/128)/(8*np.sqrt(2*np.pi))
    mix=W@profiles_in
    # Verify spectral centroid against a separate brightness-weighted average.
    widths=-np.diff(np.asarray(meta["edges_kms"])[19:85])
    if widths.shape!=v.shape or min(widths)<=0:
        raise ValueError("Invalid optical velocity widths")
    np.testing.assert_allclose((mix@(widths*v))/(mix@widths),W@speed,rtol=0,atol=1e-6)
    return mix.reshape(6,256,-1)*f[...,None]

def classify(ref,test):
    # Last two dimensions are ring and phase. Compare families after minimizing
    # over pattern and damping. No noise realizations enter template construction.
    dist=((test[...,None,None,:,:]-ref)**2).sum(axis=(-2,-1)).min(axis=-2)
    accuracy=[]
    for j in (1,2):
        score=dist[...,0]-dist[...,j]
        accuracy.append(.5*((score[:,0]<0).mean(-1)+(score[:,j]>0).mean(-1)))
    return np.array(accuracy)

if __name__=="__main__":
    for tag,rec in zip(("NA","R"),meta["files"],strict=True):
        im,c=tracer(tag,folder)
        f=map_coordinates(im,offsets+np.array(c)[:,None,None],order=1)
        kernels=[("full",cov(rec))]
        if tag=="NA":
            kernels.append(("extra",cov(rec)-cov(meta["files"][1])))
        pieces=list(noise(folder/"noise_cubes"/rec["file"]))
        for kind,C in kernels:
            W,r,t=transfer(C)
            ref=np.zeros((5,3,6,7))
            trials=np.empty((4,3,144,6,7))
            for h in range(-1,4):
                for k in range(3):
                    s=spectra(k,h,W,r,t,f)
                    ref[h+1,k]=fit(s[None],f,start)[0]
                    if h>=0:
                        trials[h,k]=np.concatenate([fit(chunk+s,f,start) for a in pieces for chunk in np.split(a,6)])
                print(tag,kind,"completed",h,flush=True)
            key=tag+"_"+kind
            out[key+"_reference"]=ref
            out[key+"_trials"]=trials
            a=ref[:,:,:,3:5]
            b=trials[:,:,:,:,3:5]
            print(key,"peak circular leakage",np.max(abs(a[0])),
                  "median sigma",np.median(np.std(b,axis=2,ddof=1)))
            print("raw accuracy",classify(a[1:],b))
            # Oracle control removes known circular leakage for the true input.
            print("oracle accuracy",classify(a[1:]-a[0],b-a[0,:,None]))
            for j in (1,2):
                print("halo",j,"raw distances",np.linalg.norm(a[1:,0]-a[1:,j],axis=(1,2)),
                      "net",np.linalg.norm((a[1:,0]-a[0,0])-(a[1:,j]-a[0,j]),axis=(1,2)))
    np.savez_compressed("trials.npz",**out)
