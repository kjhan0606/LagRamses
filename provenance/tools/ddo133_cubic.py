"""Third-order fixed-pressure velocity diagnostic for DDO 133."""
from pathlib import Path
import sys
import numpy as np
from ddo133_gradient import read, RESULTS, TASKS, grid, MESHES, write_csv
from ddo133_mass import KPC, DENSE
from ddo133_phase import sample, solve, field, advect, harmonic, los3, RINGS


def response(r,v,acc,maximum):
    modes={0:-acc.mean(-1)}
    modes.update({m:-harmonic(acc,m) for m in range(2,maximum+1,2)})
    np.testing.assert_allclose(field(modes),-acc,atol=1.e-9,rtol=1.e-10)
    return {m:solve(r,v,m,x) for m,x in modes.items()}


def series(r,v,F):
    first={m:solve(r,v,m,x) for m,x in F.items()}
    second=response(r,v,advect(r,first),8)
    # Polarization cancels both self terms, retaining both ordered products.
    def mixed(sign):
        return advect(r,{m:first.get(m,0)+sign*x for m,x in second.items()})
    cross=(mixed(1)-mixed(-1))/2
    third=response(r,v,cross,12)
    return np.array([los3(x) for x in (first,second,third)])


def key(t):
    return t["mesh"],float(t["step"]),t["profile"],t["law"],int(t["index"]),float(t["ring"])


def run(base,out):
    prior={key(t):t for t in read(RESULTS/"ddo133_phase_1754077/products/rings.csv")}
    assert len(prior)==756
    refs=read(RESULTS/"ddo133_domain_1754053/products/diagnostics.csv")
    ids={int(t["index"]) for t in refs}
    choices=[t for t in read(RESULTS/"ddo133_support_1754018/products/selected.csv") if int(t["index"]) in ids]
    assert len(choices)==6 and {(t["task"],t["light"],t["gas"]) for t in choices}=={("5","extended","robust")}
    profiles={t["profile"]:np.array([float(t[f"p{int(a)}"]) for a in RINGS])
              for t in read(RESULTS/"ddo133_gradient_1754035/products/slopes.csv")
              if t["gas"]=="robust" and t["profile"].endswith("deg2")}
    records,summary=[],[]
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        models=[("qumond",45,0)]+[("dc14",int(t["index"]),labels.index(("dc14",float(t["ds"]),float(t["dc"])))) for t in choices]
        for mesh,(box,n) in MESHES.items():
            for step in (11.,5.5,1.):
                a=np.arange(110.,165.01,step)
                idx=np.searchsorted(a,RINGS)
                np.testing.assert_array_equal(a[idx],RINGS)
                di=np.searchsorted(DENSE,a)
                np.testing.assert_array_equal(DENSE[di],a)
                r=a*KPC
                fields={m:sample(data[f"extended_robust_{mesh}_{m}_plane"],r,box/n) for m in ("q","g")}
                for profile,p in profiles.items():
                    slope=np.polyval(np.polyfit(np.log(RINGS),p,1),np.log(a))
                    np.testing.assert_allclose(slope[idx],p,atol=1.e-11)
                    for law,i,j in models:
                        mono,F=fields["q" if not j else "g"]
                        v=np.sqrt(mono*r+h[j,di]-64*slope)
                        terms=series(r,v,F)[:,idx]
                        if not j and profile=="pad0_deg2":
                            half=series(r,v,{m:x/2 for m,x in F.items()})[:,idx]
                            np.testing.assert_allclose(half,terms/np.array([2,4,8])[:,None],atol=1.e-9)
                        meta=dict(mesh=mesh,step=step,profile=profile,law=law,index=i)
                        for ring,(one,two,three) in zip(RINGS,terms.T):
                            row=dict(**meta,ring=ring)
                            ref=prior.pop(key(row))
                            for value,label in [(one,"linear"),(two,"correction")]:
                                expected=complex(float(ref[label+"_real"]),float(ref[label+"_imag"]))
                                np.testing.assert_allclose(value,expected,atol=1.e-10,rtol=1.e-10)
                            records.append(dict(**row,cubic_real=three.real,cubic_imag=three.imag))
                        if not j:
                            q=terms
                            continue
                        for region,section in [("all",slice(None)),("inner4",slice(1,-1)),("central2",slice(2,-2))]:
                            a1,a2,a3=(q-terms)[:,section]
                            norm=np.linalg.norm
                            summary.append(dict(**meta,region=region,linear=norm(a1),second=norm(a2),
                                third=norm(a3),ratio=norm(a3)/norm(a2),through2=norm(a1+a2),
                                through3=norm(a1+a2+a3)))
    assert not prior and len(summary)==324
    out.mkdir()
    write_csv(out/"rings.csv",records)
    write_csv(out/"separation.csv",summary)
    stats=[]
    for region in ("all","inner4","central2"):
        for step in (11.,5.5,1.):
            group=[s for s in summary if s["region"]==region and s["step"]==step]
            ratio=np.array([s["ratio"] for s in group])
            assert len(group)==36 and np.isfinite(ratio).all()
            stats.append(dict(region=region,step=step,minimum=min(ratio),median=np.median(ratio),
                              maximum=max(ratio),nondecreasing=sum(ratio>=1)))
    write_csv(out/"summary.csv",stats)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
