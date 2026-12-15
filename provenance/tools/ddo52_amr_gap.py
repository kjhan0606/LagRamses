"""Compare two AMR spacings with the same halo and three fixed angular rings."""
import csv
import sys
import json
from pathlib import Path
import numpy as np
from ddo52_fixed_field import halo_predictions,contrast,PRIMARY,LIGHT

stellar=json.loads(LIGHT.read_text())["mass_Msun_ML05"]["measured_inner_plus_outer_exponential"]
radius=np.array(PRIMARY)*10300*np.pi/648000
a0=1.2e-10


def gaps(key,b,q):
    _,haloes,_=halo_predictions(radius,np.arange(3),stellar,b,key)
    answer={}
    for h in haloes:
        for family,column in (("nfw","primary_contrast_dex"),("dc14","dc14_primary_contrast_dex")):
            value=h[column]
            if value is None:
                raise ValueError("Outside calibrated halo radii")
            answer[key,family,h["stellar_offset_dex"],h["concentration_offset_dex"]]=q-value
    if len(answer)!=18:
        raise ValueError("Incomplete halo grid")
    return answer


def fields(key,pair):
    b,q=pair
    for row in pair:
        np.testing.assert_allclose(contrast(radius,np.array(row["g_over_a0"])),row["bend"],atol=1e-13,rtol=0)
    return gaps(key,a0*np.array(b["g_over_a0"]),q["bend"])


old=Path("provenance/results/ddo52_force_grid_1630196")
with (old/"resolution_rings.csv").open() as stream:
    samples={(r["weighting"],int(r["mesh"]),r["model"],float(r["angle_arcsec"])):float(r["g_m_s2"])
             for r in csv.DictReader(stream)}
with (old/"resolution_gaps.csv").open() as stream:
    archived={(r["weighting"],r["halo"],float(r["stellar_offset_dex"]),float(r["concentration_offset_dex"])):r
              for r in csv.DictReader(stream)}
if len(archived)!=36:
    raise ValueError("Incomplete reference")
for n in (128,256,512):
    for key in ("natural","robust"):
        b,q=[np.array([samples[key,n,model,angle] for angle in PRIMARY]) for model in ("newtonian","qumond")]
        for identity,value in gaps(key,b,contrast(radius,q)).items():
            np.testing.assert_allclose(value,float(archived[identity][f"gap_{n}_dex"]),atol=1e-12,rtol=0)

if sys.argv[1:] not in ([],["--native"]):
    raise ValueError("Unknown option")
native=bool(sys.argv[1:])
all_rows={}
for n in ((128,256,512) if native else (128,256)):
    data=json.loads(Path(f"extent{n}.json").read_text())
    for case in data["cases"]:
        key=case["map"]
        a,m,u=[fields(key,p) for p in (case["amr"],case["matched"],data["uniform"][key])]
        for ident,value in a.items():
            tag=(*ident,case["radius"],case["height"])
            row=all_rows.setdefault(tag,dict())
            if n in row:
                raise ValueError("Duplicate case")
            row[n]=(value,m[ident],u[ident])
if len(all_rows)!=144:
    raise ValueError("Incomplete matched design")
if native:
    with open("native.csv","x") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow("map halo stellar_offset concentration_offset radius height amr128 amr256 amr512 matched512 full512 mesh512 source512 shift1 shift2".split())
        for tag,row in sorted(all_rows.items()):
            a,m,u=row[512]
            b,c=row[256][0],row[128][0]
            w.writerow([*tag,c,b,a,m,u,a-m,m-u,b-c,a-b])
    for family in ("nfw","dc14"):
        for R in (6,8):
            for Z in (1,2):
                sample=np.array([[v[n] for n in (128,256,512)] for k,v in all_rows.items()
                                 if k[1]==family and k[-2:]==(R,Z)])
                if sample.shape!=(18,3,3) or not np.isfinite(sample).all():
                    raise ValueError("Invalid paired grid")
                a,m,u=sample[:,2,:].T
                d1,d2=np.diff(sample[:,:,0],axis=1).T
                print(family,R,Z,"range",min(a),max(a),"mesh",max(abs(a-m)),
                      "source",max(abs(m-u)),"shift",max(abs(d2)),
                      "shrinking",sum(abs(d2)<abs(d1)),"nonnegative",sum(sample[:,:,0].max(axis=1)>=0))
with open("gaps.csv","x") as out:
    w=csv.writer(out,lineterminator="\n")
    w.writerow("map halo stellar_offset concentration_offset radius height amr128 matched128 full128 amr256 matched256 full256 mesh256 source256 shift_amr".split())
    for tag,row in sorted(all_rows.items()):
        a,m,u=row[256]
        w.writerow([*tag,*row[128],*row[256],a-m,m-u,a-row[128][0]])
for family in ("nfw","dc14"):
    for height in (1,2):
        selected=[v for k,v in all_rows.items() if k[1]==family and k[-2:]==(8,height)]
        if len(selected)!=18:
            raise ValueError("Incomplete selection")
        a,m,u=np.array([r[256] for r in selected]).T
        b=np.array([r[128][0] for r in selected])
        print(family,height,"range",min(a),max(a),"mesh",max(abs(a-m)),"source",max(abs(m-u)),
              "shift",max(abs(a-b)),"sign changes",sum(a*b<=0))
values=np.array([list(v.values()) for v in all_rows.values()])
print("all",values.shape,values.min(),values.max())
