"""Use the same halo assignment at all nested angles and resolutions."""
import csv
import json
import numpy as np
from pathlib import Path
from ddo52_fixed_field import halo_predictions,contrast,PRIMARY,LIGHT

mass=json.loads(LIGHT.read_text())["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
radius=np.array(PRIMARY)*10300*np.pi/648000
with open("prior.csv") as f:
    old={(r["map"],r["halo"],float(r["stellar_offset"]),float(r["concentration_offset"]),
          int(r["radius"]),int(r["height"])):r for r in csv.DictReader(f)}
if len(old)!=144:
    raise ValueError("Incomplete reference")

def controls(pair,k,count):
    b,q=[np.array((x if count==4096 else x[f"n{count}"])["g_over_a0"]) for x in pair]
    Q=contrast(radius,q)
    E=contrast(radius,b/(-np.expm1(-np.sqrt(b))))
    result={("rar",0.,0.):Q-E}
    _,halos,_=halo_predictions(radius,np.arange(3),mass,1.2e-10*b,k)
    for h in halos:
        for name,col in (("nfw","primary_contrast_dex"),("dc14","dc14_primary_contrast_dex")):
            result[name,h["stellar_offset_dex"],h["concentration_offset_dex"]]=Q-h[col]
    if len(result)!=19:
        raise ValueError("Incomplete grid")
    return result

results={}
for n in (128,256,512):
    data=json.loads(Path(f"extent{n}.json").read_text())
    for case in data["cases"]:
        k=case["map"]
        for count in (128,2048,4096):
            a,m,u=[controls(pair,k,count) for pair in (case["amr"],case["matched"],data["uniform"][k])]
            for ident,v in a.items():
                tag=k,*ident,case["radius"],case["height"]
                if count==128 and ident[0]!="rar":
                    np.testing.assert_allclose(v,float(old[tag][f"amr{n}"]),atol=1e-12,rtol=0)
                row=results.setdefault(tag,{})
                if (n,count) in row:
                    raise ValueError("Duplicate setting")
                row[n,count]=(v,m[ident],u[ident])
if len(results)!=152:
    raise ValueError("Incomplete settings")
with open("paired.csv","x") as out:
    w=csv.writer(out,lineterminator="\n")
    w.writerow("map control stellar concentration R Z mesh nphi amr matched full".split())
    for tag,row in sorted(results.items()):
        for key,value in sorted(row.items()):
            w.writerow([*tag,*key,*value])
for family in ("rar","nfw","dc14"):
    rows=[v for t,v in results.items() if t[1]==family]
    x=np.array([[[v[n,c] for c in (128,2048,4096)] for n in (128,256,512)] for v in rows])
    if x.shape!=(8 if family=="rar" else 72,3,3,3) or not np.isfinite(x).all():
        raise ValueError("Bad result grid")
    a,m,u=x[:,:,-1,:].transpose(2,0,1)
    d1,d2=np.diff(a,axis=1).T
    print(family,len(a),"nonnegative",sum(a.max(axis=1)>=0),"finest",a[:,-1].min(),a[:,-1].max(),
          "max mesh fine",max(abs(a[:,-1]-m[:,-1])),"max last step",max(abs(d2)),
          "shrinking",sum(abs(d2)<abs(d1)),"max angular shift 128,2048",
          np.max(abs(a-x[:,:,0,0])),np.max(abs(a-x[:,:,1,0])))
