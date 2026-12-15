"""Check the three-ring mass comparison directly from the saved three-dimensional solutions."""
from pathlib import Path
import csv
import itertools
import json
from math import log, log10, sqrt, isclose, isfinite

# Speeds in km/s. Iorio et al. table, 36, 72, 108 arcsec. The second
# reduction keeps the same published drift and uses no new error estimates.
OBS=(34.82,43.82,53.2)
ERR=(2.73,4.36,4.46)
ALT=tuple(sqrt(v*v+d*d) for v,d in zip((34.227,45.791,50.197),(.22,2.26,11.20)))
KPC=3.0856775814913673e19
SOLAR=(10.3e5)**2/(1000*280.9*10**(-.4*3.24))
FIT="measured_inner_plus_outer_exponential"
PRIMARY=("S4G_asymptotic",FIT,"Dale_table2")
STRESS=("Dale_low","Dale_high")
OLD="Dale_aperture"
SOURCES=PRIMARY+STRESS+(OLD,)
FLUX={FIT:2.535771367712319,"S4G_asymptotic":3631e3*10**(-.4*15.487),
      "Dale_table2":4.27,"Dale_low":3.69,"Dale_high":4.85,OLD:4.3}


def check(a,b):
    if not isclose(float(a),float(b),rel_tol=2.e-11,abs_tol=3.e-13):
        raise ValueError((a,b))


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def speed_check(row,force):
    model=row["assignment"]
    ml=float(row["ml"])
    source=row["photometry"]
    stars=SOLAR*ml*FLUX[source]
    check(stars,row["stellar_total_msun"])
    check(stars/(SOLAR*.5*FLUX[FIT]),row["stellar_factor"])
    hmass=SOLAR*.5*FLUX[FIT] if model=="held" else stars
    if model!="none":
        mass,rv,c=(float(row[k]) for k in ("m200_msun","r200_kpc","c200"))
        x=mass/10**11.590
        check(.0702*mass/(x**-1.376+x**.608)*10**float(row["ds"]),hmass)
        check(rv**3,4.30091727003628e-6*mass/(100*.0704**2))
        z=mass*.704/1e12
        check(c,6.60*z**(-.110)*(1+(z/2e6)**.4)*10**float(row["dc"]))
    m=[]
    for arc in (36,72,108):
        ring=force[arc]
        r=float(ring["radius_kpc"])
        check(r,arc*10.3e3*3.141592653589793/648000)
        check(row["gas_msun"],ring["gas_msun"])
        check(row["stellar_mesh_msun"],ring["stellar_mesh_msun"])
        si=float(ring["qumond_si" if model=="none" else "baryon_si"])
        v2=si*r*KPC/1e6
        if model!="none":
            def f(u):
                return log(1+u)+1/(1+u)-1
            v2+=4.30091727003628e-6*(1-.046/.272)*mass*f(c*r/rv)/(f(c)*r)
        check(sqrt(v2),row["v"+str(arc)])
        m.append(sqrt(v2))
    # Bisect in units of the quoted velocity errors. No matrix or linear program.
    def possible(t):
        return (max((v-t*e)/u for v,e,u in zip(OBS,ERR,m))
                 <= min((v+t*e)/u for v,e,u in zip(OBS,ERR,m)))
    lo,hi=0.,100.
    for _ in range(64):
        mid=(lo+hi)/2
        if possible(mid):
            hi=mid
        else:
            lo=mid
    check(hi,row["inflation"])
    check(max(abs(v-u)/e for v,e,u in zip(OBS,ERR,m)),row["unscaled"])
    check(max((v-e)/u for v,e,u in zip(OBS,ERR,m)),row["scale_low"])
    check(min((v+e)/u for v,e,u in zip(OBS,ERR,m)),row["scale_high"])
    check(m[-1]/m[0],row["ratio"])
    check(2*(log10(m[1]/m[0])-log(2.)/log(3.)*log10(m[2]/m[0])),row["bend"])
    # Direct inversion of the two adjacent differences of natural log speeds.
    a,b,c=[(e/v)**2 for e,v in zip(ERR,OBS)]
    for obs,k in ((OBS,"D_shape"),(ALT,"D_refit_same_weights")):
        x,y,z=[log(v/u) for v,u in zip(obs,m)]
        d2=((b+c)*(y-x)**2+2*b*(y-x)*(z-y)+(a+b)*(z-y)**2)/(a*b+a*c+b*c)
        check(sqrt(d2),row[k])


def compile_rows():
    rows=[]
    for i,weight in enumerate(("natural","robust")):
        for run,methods in (("ml",(FIT,PRIMARY[0],OLD)),("table2",(PRIMARY[2],*STRESS))):
            path=Path(f"{run}_{i}")
            for mesh in (256,512):
                raw=read(path/f"rings_{mesh}.csv")
                fit=read(path/f"shape_{mesh}.csv")
                for z in raw+fit:
                    if (z["weighting"]!=weight or int(z["mesh"])!=mesh or z["photometry"] not in methods
                           or float(z["ml"]) not in (.5,.7)):
                        raise ValueError("Mislabeled row")
                for source,ml in itertools.product(methods,(.5,.7)):
                    def keep(z):
                        return z["photometry"]==source and float(z["ml"])==ml
                    force={int(float(z["angle_arcsec"])):z for z in raw if keep(z)}
                    if sorted(force)!=list(range(9,109,9)) or len(raw)!=72:
                        raise ValueError("Incomplete ring set")
                    members=[z for z in fit if keep(z)]
                    expected={("none",0.,0.),("held",0.,0.)}|{("reassigned",ds,dc)
                              for ds in (-.15,0.,.15) for dc in (-.11,0.,.11)}
                    if len(members)!=11 or {(m["assignment"],float(m["ds"]),float(m["dc"])) for m in members}!=expected:
                        raise ValueError("Missing halo")
                    for row in members:
                        speed_check(row,force)
                        rows.append(row)
    return rows


def summarize(rows,src,ml):
    group=[row for row in rows if row["photometry"] in src and float(row["ml"]) in ml]
    q=[r for r in group if r["assignment"]=="none"]
    held=[r for r in group if r["assignment"]=="held"]
    halos=[r for r in group if r["assignment"]=="reassigned"]
    nom=[r for r in halos if float(r["ds"])==float(r["dc"])==0.]
    if not len(q)==len(held)==len(nom)==len(src)*len(ml)*4:
        raise ValueError("Bad number of runs")
    def span(vals):
        if not all(isfinite(t) for t in vals):
            raise ValueError("Nonfinite value")
        return [min(vals),max(vals)]
    def stats(g):
        ans={k:span([float(r[k]) for r in g]) for k in ("stellar_total_msun","inflation","unscaled","ratio",
            "v36","v72","v108","D_shape","D_refit_same_weights","bend","scale","scale_low","scale_high")}
        ans["raw_compatible"]=sum(float(r["unscaled"])<=1 for r in g)
        ans["scaled_compatible"]=sum(float(r["inflation"])<=1 for r in g)
        return ans
    def delta(h,k):
        keys=("weighting","mesh","photometry","ml")
        def tag(r):
            return tuple(r[u] for u in keys)
        ref={tag(r):float(r[k]) for r in q}
        return span([ref[tag(r)]-float(r[k]) for r in h])
    return dict(q=stats(q),nom=stats(nom),held=stats(held),all_nfw=stats(halos),
               signed_Q_minus_NFW={key:{k:delta(h,k) for k in ("D_shape","D_refit_same_weights","inflation","unscaled")}
                       for key,h in (("nom",nom),("held",held),("all",halos))})


def main():
    rows=compile_rows()
    if len(rows)!=528:
        raise ValueError("Incomplete comparison")
    result={k:summarize(rows,g,(.50,.70)) for k,g in
            (("primary",PRIMARY),("stress",STRESS),("all_unrounded",PRIMARY+STRESS))}
    report=[]
    for src,ml in itertools.product(SOURCES,(.5,.7)):
        data=summarize(rows,(src,),(ml,))
        result[f"{src}_{ml}"]=data
        rec=dict(photometry=src,ml=ml,flux=FLUX[src],mass=data["q"]["stellar_total_msun"][0])
        for name in ("q","nom","held","all_nfw"):
            for k in ("inflation","unscaled","D_shape","D_refit_same_weights","scale"):
                for suffix,val in zip(("lo","hi"),data[name][k]):
                    rec[f"{name}_{k}_{suffix}"]=val
        report.append(rec)
    for fname,items in (("summary.csv",report),("predictions.csv",rows)):
        with open(fname,"x",newline="") as f:
            out=csv.DictWriter(f,fieldnames=list(items[0]),lineterminator="\n")
            out.writeheader()
            out.writerows(items)
    Path("results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("PASS. 48 fields, 528 profile checks, 2 velocity reductions.")


if __name__=="__main__":
    main()
