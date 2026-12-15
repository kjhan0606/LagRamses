"""DDO 133 linear-response domain in the six selected DC14 comparisons."""
from pathlib import Path
import sys
import numpy as np
from ddo133_gradient import read, RESULTS, TASKS, grid, MESHES, forces, NATIVE, OUTER, R, RADII, solve, write_csv


def amplitudes(v,F,order):
    omega=v/R
    k=np.gradient(v,R,axis=-1,edge_order=order)+omega
    amps=[]
    for m in (2,4):
        z=.5*omega+1j*m*(omega-10.)
        fr,ft=F[m]
        den=z*z+2*omega*k
        amp=np.hypot(abs((z*fr+2*omega*ft)/den),abs((z*ft-k*fr)/den))/v
        if order==2:
            np.testing.assert_allclose(amp,solve(v,m,fr,ft,10.,.5)[2],atol=1.e-11,rtol=0.)
        amps.append(amp)
    return k/omega,*amps


def run(base,out):
    parent=RESULTS/"ddo133_gradient_1754035/products"
    refs=read(parent/"fits.csv")
    strong={int(t["index"]) for t in refs if int(t["previous"])}
    assert len(strong)==6
    slopes={(t["gas"],t["profile"]):np.array([float(t[f"p{int(a)}"]) for a in RADII[OUTER]])
            for t in read(parent/"slopes.csv")}
    rows=[]
    sig=np.arange(0,10.001,.025)
    for t in read(RESULTS/"ddo133_support_1754018/products/selected.csv"):
        index=int(t["index"])
        if index not in strong:
            continue
        task=int(t["task"])
        ml,i=TASKS[task]
        light,gas=t["light"],t["gas"]
        with np.load(base/f"ddo133_mass_1753409_{task}/products/planes.npz") as data:
            labels,h=grid(float(data[light+"_mass"]),ml,"assigned")
            j=labels.index(("dc14",float(t["ds"]),float(t["dc"])))
            for mesh,(box,n) in MESHES.items():
                key=f"{light}_{gas}_{mesh}_"
                for law,m in (("qumond","q"),("dc14","g")):
                    monopole,F=forces(data[key+m+"_plane"],box/n,data[key+m+"_mean"][1])
                    v2=monopole*R+(h[j,NATIVE[OUTER]] if m=="g" else 0.)
                    for name in ("pad0_deg2","pad2_deg2"):
                        v=np.sqrt(v2-sig[:,None]**2*slopes[gas,name])
                        assert np.isfinite(v).all() and v.min()>0
                        for order in (1,2):
                            k,a,b=amplitudes(v,F,order)
                            ratio=a+b
                            valid=(k.min(1)>0)&(ratio.max(1)<.2)
                            assert valid[0]
                            fail=np.flatnonzero(~valid)
                            at=int(np.flatnonzero(sig==8)[0])
                            r=ratio[at].argmax()
                            rows.append(dict(index=index,gas=gas,mesh=mesh,law=law,profile=name,edge=order,
                                valid8=int(valid[at]),min_k=k[at].min(),peak=ratio[at,r],m2=a[at,r],m4=b[at,r],
                                radius=RADII[OUTER][r],first_fail=sig[fail[0]] if len(fail) else None,
                                transitions=np.count_nonzero(np.diff(valid))))
    assert len(rows)==144
    stats=[]
    for order in (1,2):
        for name in ("pad0_deg2","pad2_deg2"):
            sub=[r for r in rows if r["edge"]==order and r["profile"]==name]
            for i in strong:
                if order==2:
                    t,=[t for t in refs if int(t["index"])==i and t["profile"]==name]
                    assert min(r["valid8"] for r in sub if r["index"]==i)==int(t["valid"])
            for law in ("qumond","dc14"):
                tests=[r for r in sub if r["law"]==law]
                bad=[r for r in tests if not r["valid8"]]
                fs=[r["first_fail"] for r in tests if r["first_fail"] is not None]
                stats.append(dict(edge=order,profile=name,law=law,bad8=len(bad),total=len(tests),
                    kmin=min(r["min_k"] for r in tests),peakmin=min(r["peak"] for r in tests),
                    peakmax=max(r["peak"] for r in tests),radii=" ".join(map(str,sorted({r["radius"] for r in bad}))),
                    failed_by10=len(fs),first=min(fs,default=None),last=max(fs,default=None),
                    changes=max(r["transitions"] for r in tests)))
    out.mkdir()
    write_csv(out/"summary.csv",stats)
    write_csv(out/"diagnostics.csv",rows)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
