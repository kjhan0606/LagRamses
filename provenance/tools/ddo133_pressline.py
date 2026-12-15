"""Beam-mixed spectra with stationary pressure support and a bounded halo oval."""
import csv
import numpy as np
from scipy.ndimage import map_coordinates
from ddo133_beamline import (transfer,cov,mix_spectra,rings,meta,noise,folder,
                             tracer,offsets,start,fit,inc,third)
from ddo133_support import fit as fit_oval
from ddo133_fourfold import forces,solve,R,grid,NATIVE,OUTER

with np.load("planes.npz") as data:
    key="extended_robust_fine_"
    (q,Q),(b,B)=[forces(data[key+m+"_plane"],32/512,data[key+m+"_mean"][1]) for m in ("q","g")]
    labels,h=grid(float(data["extended_mass"]),.5,"assigned")
    ids=[labels.index((name,0.,0.)) for name in ("qumond","nfw","dc14")]
    v2=np.stack([q*R]+[b*R+h[j,NATIVE[OUTER]] for j in ids[1:]])
with open("slopes.csv") as src:
    row=next(x for x in csv.DictReader(src) if x["gas"]=="robust" and x["profile"]=="pad0_deg1")
    slope=np.array([float(row[f"p{int(r)}"]) for r in rings])
np.testing.assert_allclose(slope,2.99067816129178)

def harmonics(speed,F,oval=None):
    fr,ft=F[2]
    if oval is not None:
        tide=complex(oval["c"],oval["d"])
        fr=fr-2*tide*R/R[-1]**2
        ft=ft-2j*(complex(oval["a"],oval["b"])+tide*(R/R[-1])**2)/R
    first,two,e2,k=solve(speed,2,fr,ft,10.,.5)
    four,fifth,e4,_=solve(speed,4,*F[4],10.,.5)
    first[:6]+=speed*np.sin(inc)
    if min(k)<=0 or not np.isfinite(first+two+four+fifth).all():
        raise ValueError("Invalid local flow")
    return np.stack([first,two+four,fifth]),e4,max(e2+e4),two

def spectral_model(C,W,r,t,f):
    los=np.zeros_like(r)
    for m,coeff in zip((1,3,5),C,strict=True):
        los+=np.interp(r,rings,coeff[:6])*np.cos(m*t)+np.interp(r,rings,coeff[6:])*np.sin(m*t)
    return mix_spectra(los,W,f)

out={}
flows={}
for label,support in (("cold",0.),("fixed",128.),("gradient",64*slope)):
    speeds=np.sqrt(v2-support)
    raw=[harmonics(u,F) for u,F in zip(speeds,(Q,B,B))]
    if label=="cold":
        np.testing.assert_allclose(np.stack([x[3] for x in raw]),third[3],rtol=0,atol=1e-9)
    peaks=np.array([x[2] for x in raw])
    print(label,"max amplitudes",peaks,flush=True)
    out[label+"_peaks"]=peaks
    if peaks.max()>=.2:
        continue
    C=[x[0] for x in raw]
    for j in (1,2):
        delta=C[0][1]-C[j][1]
        o=fit_oval(speeds[j],B,raw[j][1],np.eye(12),delta)
        adjusted,_,peak,_=harmonics(speeds[j],B,o)
        if peak>.2+1e-9 or o["strength"]>.1+1e-9:
            raise ValueError("Oval cap exceeded")
        C.append(adjusted)
        out[f"{label}_potential{j}"]=np.array([o[k] for k in ("a","b","c","d","strength","amp")])
        print(label,j,"intrinsic distances",np.linalg.norm(delta),np.linalg.norm(C[0][1]-adjusted[1]),flush=True)
    flows[label]=out[label+"_flows"]=np.stack(C)

if not flows:
    raise ValueError("No common weak settings")
rows=[]
for tag,rec in zip(("NA","R"),meta["files"],strict=True):
    im,c=tracer(tag,folder)
    f=map_coordinates(im,offsets+np.array(c)[:,None,None],order=1)
    W,r,t=transfer(cov(rec))
    pieces=list(noise(folder/"noise_cubes"/rec["file"]))
    for label,C in flows.items():
        refs=[]
        trials=[]
        for model in C:
            s=spectral_model(model,W,r,t,f)
            refs.append(fit(s[None],f,start)[0])
            trials.append(np.concatenate([fit(chunk+s,f,start) for a in pieces for chunk in np.split(a,6)]))
        key=tag+"_"+label
        ref=out[key+"_ref"]=np.stack(refs)
        obs=out[key+"_obs"]=np.stack(trials)
        for m in (3,5):
            # Third alone or third and fifth together. First never enters the score.
            x=ref[:,:,3:m+2].reshape(5,-1)
            y=obs[:,:,:,3:m+2].reshape(5,144,-1)
            for j,name in enumerate(("nfw","dc14","nfw_oval","dc14_oval"),1):
                diff=x[0]-x[j]
                score=(y[[0,j]]-(x[0]+x[j])/2)@diff
                if not np.isfinite(score).all() or np.any(score==0):
                    raise ValueError("Invalid scores")
                a,b=(score[0]>0).mean(),(score[1]<0).mean()
                rows.append(dict(beam=tag,support=label,max_order=m,halo=name,gap=np.linalg.norm(diff),
                                 qumond=a,halo_recall=b,balanced=(a+b)/2))
        print(key,"third",np.round([z["balanced"] for z in rows[-8:-4]],4),
              "joint",np.round([z["balanced"] for z in rows[-4:]],4),flush=True)
with open("scores.csv","w") as stream:
    wr=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
    wr.writeheader()
    wr.writerows(rows)
np.savez_compressed("trials.npz",**out)
