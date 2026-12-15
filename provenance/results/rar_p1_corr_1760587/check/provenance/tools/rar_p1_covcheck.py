"""Check the three-speed covariance bounds with decimal logs and independent contrasts."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import csv

getcontext().prec=60
def rows(file):
    with Path(file).open() as stream:
        return list(csv.DictReader(stream))

def group(k):
    root="provenance/results/"
    return rows(root+{"baseline":"rar_marginal_1759449/ddo52.csv",
        "mass":"ddo52_mass_audit_1759626/predictions.csv",
        "kin":"ddo52_hi_refit_1746289/products/comparison.csv"}[k])

def identity(row,phase):
    return (phase,row.get("weighting",row.get("map")), row["mesh"],
        row.get("source",row.get("photometry","measured_inner_plus_outer_exponential")),D(row.get("ml","0.5")))

def index(phase):
    return {(*identity(row,phase),row["model"],D(row["ds"]),D(row["dc"])):
           [D(row["v"+u]) for u in ("36","72","108")] for row in group(phase)
           if row.get("region","full_ring")=="full_ring" and row.get("assignment")!="held"}

models={**index("baseline"),**index("mass")}
data=[r for r in group("kin") if D(r["radius_arcsec"]) in [36,72,108]]
obs=[D(r["vcirc_published_km_s"]) for r in data]
s=[D(r["vcirc_published_sigma_km_s"])/v for v,r in zip(obs,data)]
alt=[(D(r["vrot_refit_km_s"])**2+D(r["vadrift_published_km_s"])**2).sqrt() for r in data]
d0=(s[0]**2+s[1]**2)*(s[0]**2+s[2]**2)-s[0]**4

def compare(model,v,x,y,t):
    # A different basis in natural logs, both velocities referred to the inner ring.
    z=[(a/b).ln() for a,b in zip(v,model)]
    p,r=z[1]-z[0],z[2]-z[0]
    u,m,w=s
    h=u*u+m*m-2*x*u*m
    k=u*u+w*w-2*t*u*w
    b=u*u-x*u*m-t*u*w+y*m*w
    return (p*p*k+r*r*h-2*p*r*b)/d0,(h*k-b*b)/d0

def minimum(c,a,b,d):
    # Minimize over the other pair of unit vectors at fixed adjacent correlation.
    # End points and the isolated zero of the derivative cover the entire interval.
    choices=[D(-1),D(1)]
    if a and b*d/a>0:
        u=((b*d/a)**2-b*b-d*d)/(2*b*d)
        if abs(u)<1:
            choices.append(u)
    return min(c+a*u-max(D(0),b*b+d*d+2*b*d*u).sqrt() for u in choices)

bounds=rows("bounds.csv")
report=[]
demo=[]
for row in bounds:
    tag=identity(row,row["phase"])
    q=models[(*tag,"qumond",0,0)]
    h=models[(*tag,"nfw_plus_baryons",D(row["ds"]),D(row["dc"]))]
    v=obs if row["metric"]=="D_shape" else alt
    def difference(x=0,y=0,t=0):
        return compare(q,v,x,y,t)[0]-compare(h,v,x,y,t)[0]
    c=difference()
    a,b,d=[difference(*p)-c for p in ((1,0,0),(0,1,0),(0,0,1))]
    f=minimum(c,a,b,d)
    e=minimum(c,(a+b)/2,(a+b)/2,d)
    for key,val in zip(("c","a","b","d","all_min","equal_min"),(c,a,b,d,f,e)):
        assert abs(D(row[key])-val)<D("5e-12")
    eps=-f/(c-f) if f<0<c else (D(0) if c>0 else D(1))
    assert abs(D(row["all_independent"])-eps)<D("5e-12")
    dec=D(".1")*c+D(".9")*f
    if tag[0]=="baseline":
        assert c>0 and e>0 and dec>0
    nom=D(row["ds"])==D(row["dc"])==0
    if nom:
        assert e>0
        if tag[0]=="baseline":
            assert f>0
    if nom and tag==("mass","natural","256","Dale_table2",D(".7")) and v is obs:
        for rho in (D(0),D("0.6")):
            dm=[]
            for model in (q,h):
                num,det=compare(model,v,0,rho,0)
                assert det>0 and 1-rho**2>0
                dm.append((num/det).sqrt())
            assert (dm[0]>dm[1])==(rho==0)
            demo.append([str(t) for t in (rho,*dm)])
    report.append((tag[0],row["metric"],nom,f,e,eps,dec))
assert len(demo)==2 and len(report)==540
with open("verification.txt","x") as stream:
    print("60 decimal digits, inner-ring basis, hold the first adjacent correlation fixed.",file=stream)
    print("phase,metric,nominal_only,n,min_F,min_equal_F,max_required_independent_fraction,min_F_at_0.10,n_positive",file=stream)
    for phase in ("baseline","mass"):
        for metric in ("D_shape","D_refit_same_weights"):
            for nom in (True,False):
                subset=[t for t in report if t[0]==phase and t[1]==metric and (not nom or t[2])]
                print(phase,metric,nom,len(subset),min(t[3] for t in subset),min(t[4] for t in subset),
                      max(t[5] for t in subset),min(t[6] for t in subset),sum(t[3]>0 for t in subset),
                      file=stream,sep=",")
    print("Bright mass at 0.7, natural 256, published speeds, r12=r13=0. r23 Q NFW",file=stream)
    for rec in demo:
        print(*rec,file=stream)
    print("PASS",file=stream)
