"""Check third-harmonic classification when the generating gas response is absent."""
import csv
import numpy as np

rows=[]
with np.load("trials.npz") as z:
    for key in ("R_full","NA_full","NA_extra"):
        ref=z[key+"_reference"][1:,:,:,3:5].reshape(4,3,12)
        obs=z[key+"_trials"][:,:,:,:,3:5].reshape(4,3,144,12)
        if not (np.isfinite(ref).all() and np.isfinite(obs).all()):
            raise ValueError("Invalid spectra")
        for j,family in enumerate(("nfw","dc14"),1):
            for omit in (False,True):
                values=[]
                for h,(pattern,drag) in enumerate(((0,.5),(5,.5),(10,.2),(10,.5))):
                    allowed=np.arange(4)!=h if omit else np.ones(4,dtype=bool)
                    data=obs[h,[0,j]]
                    templates=ref[allowed][:,[0,j]]
                    dist=np.linalg.norm(data[:,:,None,None]-templates,axis=-1).min(axis=2)
                    if np.any(dist[:,:,0]==dist[:,:,1]):
                        raise ValueError("Indeterminate nearest template")
                    correct=(dist.argmin(axis=2)==np.arange(2)[:,None])
                    q,halo=correct.mean(axis=1)
                    corners=correct.reshape(2,4,36).mean(axis=(0,2))
                    values.append(correct.mean())
                    rows.append(dict(beam=key,halo=family,omit=int(omit),pattern=pattern,drag=drag,
                                     qumond=q,alternative=halo,balanced=correct.mean(),
                                     corner_min=corners.min(),corner_max=corners.max()))
                print(key,family,"omit",omit,"balanced",np.round(values,4),"mean",np.mean(values))
if len(rows)!=48:
    raise ValueError("Missing test")
with open("scores.csv","w") as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
