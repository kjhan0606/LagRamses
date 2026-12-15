"""Decompose ring-median bend gaps without opening measured velocities."""
import csv
import json
from pathlib import Path
from itertools import product
import numpy as np

t=np.log(2)/np.log(3)
w=np.array([t-1,1,-t])

def bend(x):
    if x.shape!=(3,) or not np.isfinite(x).all() or min(x)<=0:
        raise ValueError("Invalid accelerations")
    return w@np.log10(x)

def decomposition(pair):
    b,q=[np.array(p["g_over_a0"]) for p in pair]
    B,Q=bend(b),bend(q)
    np.testing.assert_allclose([B,Q],[p["bend"] for p in pair],atol=1e-13,rtol=0)
    E=bend(b/-np.expm1(-np.sqrt(b)))
    S=bend(.5*(b+np.sqrt(b*b+4*b)))
    np.testing.assert_allclose(Q-E,(Q-S)+(S-E),atol=1e-15,rtol=0)
    return B,Q,E,S,Q-E,Q-S,S-E

keys=("natural","robust")
regions=list(product(keys,(6,8),(1,2)))
levels=[128,256]+([512] if Path("extent512.json").exists() else [])
records={}
for n in levels:
    data=json.loads(Path(f"extent{n}.json").read_text())
    cases=data["cases"]
    if sorted((s["map"],s["radius"],s["height"]) for s in cases)!=regions:
        raise ValueError("Inconsistent coverage")
    for k in keys:
        records[n,k,0,0,"full"]=decomposition(data["uniform"][k])
    for s in cases:
        for method in ("amr","matched"):
            records[n,s["map"],s["radius"],s["height"],method]=decomposition(s[method])
    for k in keys:
        a=np.array([records[n,k,r,z,"amr"] for name,r,z in regions if name==k])
        m=np.array([records[n,k,r,z,"matched"] for name,r,z in regions if name==k])
        u=records[n,k,0,0,"full"]
        print(n,k,"Q-E",a[:,4].min(),a[:,4].max(),"Q-S",a[:,5].min(),a[:,5].max(),
              "max abs S-E",max(abs(a[:,6])),"mesh",max(abs(a[:,4]-m[:,4])),
              "source",max(abs(m[:,4]-u[4])),"full Q-E",u[4])
with open("controls.csv","x") as out:
    writer=csv.writer(out,lineterminator="\n")
    writer.writerow("n map R Z method baryons qumond empirical simple Q_E Q_S S_E".split())
    writer.writerows([*tag,*v] for tag,v in sorted(records.items()))

# Contrast against the empirical control for the same halo assignment.
with open("native.csv" if 512 in levels else "gaps.csv") as f:
    rows=list(csv.DictReader(f))
ids={(s["map"],s["halo"],s["stellar_offset"],s["concentration_offset"],s["radius"],s["height"]) for s in rows}
if len(ids)!=144 or len(rows)!=144:
    raise ValueError("Invalid halo comparison")
with open("partition.csv","x") as out:
    writer=csv.writer(out,lineterminator="\n")
    writer.writerow("n map halo stellar_offset concentration_offset R Z Q_H Q_E E_H".split())
    for n in levels:
        for family in ("nfw","dc14"):
            sample=[]
            for s in rows:
                if s["halo"]!=family:
                    continue
                k,r,z=s["map"],int(s["radius"]),int(s["height"])
                qe=records[n,k,r,z,"amr"][4]
                qh=float(s[f"amr{n}"])
                sample.append([qh,qe,qh-qe])
                writer.writerow([n,k,family,s["stellar_offset"],s["concentration_offset"],r,z,*sample[-1]])
            if len(sample)!=72 or not np.isfinite(sample).all():
                raise ValueError("Invalid halo grid")
            qh,qe,eh=np.array(sample).T
            print(n,family,"E-H",min(eh),max(eh),"same direction",sum(qe*eh>0),"/72")

# Alternate uniform reference has a different force stencil and ring sampling.
with open("resolution_rings.csv") as f:
    rings={}
    for s in csv.DictReader(f):
        tag=(s["weighting"],int(s["mesh"]),s["model"],float(s["angle_arcsec"]))
        if tag in rings:
            raise ValueError("Duplicate reference ring")
        rings[tag]=float(s["g_m_s2"])/1.2e-10
with open("reference.csv","x") as out:
    writer=csv.writer(out,lineterminator="\n")
    writer.writerow("n map baryons qumond empirical simple Q_E Q_S S_E".split())
    for n,k in product((128,256,512),keys):
        pair=[]
        for model in ("newtonian","qumond"):
            g=np.array([rings[k,n,model,a] for a in (36,72,108)])
            pair.append(dict(g_over_a0=g,bend=bend(g)))
        control=decomposition(pair)
        writer.writerow([n,k,*control])
        print("reference",n,k,"Q-E",control[4],"S-E",control[6])
