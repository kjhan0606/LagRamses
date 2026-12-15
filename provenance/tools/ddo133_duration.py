"""Time growth and numerical sensitivity of intrinsic DDO 133 velocity harmonics."""
from pathlib import Path
import sys
import numpy as np
from ddo133_tracer import run, read, write_csv, RESULTS, RINGS


def collect(table):
    groups={}
    for t in read(table):
        key=t["mesh"],int(t["pad"]),float(t["step"]),int(t["myr"])
        def z(name):
            return complex(float(t[name+"_real"]),float(t[name+"_imag"]))
        groups.setdefault(key,[]).append([float(t["ring"]),z("q"),z("d"),z("tangent")])
    for k,rows in groups.items():
        a=np.array(rows).T
        np.testing.assert_array_equal(a[0],RINGS)
        groups[k]=a[1:]
    return groups


def main(base,out):
    run(base,out,12,(("fine",24,1,128),))
    curves=collect(out/"rings.csv")
    old=collect(RESULTS/"ddo133_tracer_1754110/products/rings.csv")
    assert len(old)==18 and len(curves)==84
    for k,v in old.items():
        np.testing.assert_allclose(curves[k],v,atol=1.e-10,rtol=0)
    rows=[]
    norm=np.linalg.norm
    for time in range(10,121,10):
        def pair(mesh="fine",pad=0,step=1):
            q,d,t=curves[mesh,pad,step,time]
            return np.stack((q-d,q-d-t))
        ref=pair()
        high=pair(step=.5)
        for cut in (0,1):
            s=slice(cut,6-cut)
            for kind,i in [("gap",0),("shift",1)]:
                def diff(a,b=ref):
                    return norm((a-b)[i,s])
                rows.append(dict(myr=time,rings=6-2*cut,kind=kind,medium=norm(ref[i,s]),
                    high=norm(high[i,s]),coarse=diff(pair(step=2)),fine=diff(high),
                    wall12=diff(pair(pad=12)),wall24=diff(pair(pad=24),pair(pad=12)),
                    mesh=diff(pair("base")),box=diff(pair("wide"),pair("base"))))
    write_csv(out/"sensitivity.csv",rows)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
