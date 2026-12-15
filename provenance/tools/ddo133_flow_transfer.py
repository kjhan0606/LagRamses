"""Transfer between twofold-only templates and coupled first/third/fifth spectra."""
import csv
import numpy as np

rows=[]
with np.load("trials.npz") as full,np.load("previous.npz") as old:
    for tag in ("R","NA"):
        # Index four includes the circular control before four gas choices.
        oldref=old[tag+"_full_reference"][4,:,:,3:5].reshape(3,12)
        oldobs=old[tag+"_full_trials"][3,:,:,:,3:5].reshape(3,144,12)
        for pressure in ("cold","fixed","gradient"):
            ref=full[tag+"_"+pressure+"_ref"][:,:,3:5].reshape(5,12)
            obs=full[tag+"_"+pressure+"_obs"][:,:,:,3:5].reshape(5,144,12)
            for j,fam in enumerate(("nfw","dc14","nfw_oval","dc14_oval"),1):
                src=1+(j-1)%2
                for direction,x,y in (
                        ("complex_to_simple",oldref[[0,src]],obs[[0,j]]),
                        ("simple_to_complex",ref[[0,j]],oldobs[[0,src]]),
                        ("matched",ref[[0,j]],obs[[0,j]]),
                        ("null",ref[[0,j]],obs[[0,0]])):
                    score=np.linalg.norm(y-x[1],axis=-1)-np.linalg.norm(y-x[0],axis=-1)
                    if np.any(score==0) or not np.isfinite(score).all():
                        raise ValueError("Degenerate class")
                    a,b=(score[0]>0).mean(),(score[1]<0).mean()
                    acc=(a+b)/2
                    if direction=="null" and acc!=.5 or direction=="matched" and acc!=1.:
                        raise ValueError("Control failed")
                    rows.append(dict(beam=tag,support=pressure,halo=fam,direction=direction,
                                     q=a,alt=b,balanced=acc,margin_q=np.median(score[0]),
                                     margin_alt=np.median(-score[1])))
                    if direction=="complex_to_simple":
                        print(tag,pressure,fam,a,b,acc)
for direction in ("simple_to_complex","complex_to_simple"):
    group=[r for r in rows if r["direction"]==direction]
    for col in ("q","alt","balanced"):
        print(direction,col,np.percentile([r[col] for r in group],[0,50,100]))
with open("transfer.csv","w") as f:
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
