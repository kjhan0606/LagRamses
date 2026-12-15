"""Compare numerical changes with the nonlinear signal at matched radii."""
from pathlib import Path
import sys
import numpy as np
from ddo133_gradient import read, write_csv

def run(source,out):
    audit=read(source/"audit.csv")
    assert len(audit)==144
    for name in ("mass_error","angular_error","max_radial","max_tangential"):
        print(name,max(float(t[name]) for t in audit))
    rows=read(source/"rings.csv")
    assert len(rows)==108
    def vectors(mesh,pad,step,time):
        subset=[t for t in rows if (t["mesh"],float(t["pad"]),float(t["step"]),int(t["myr"]))==(mesh,pad,step,time)]
        assert [float(t["ring"]) for t in subset]==[110,121,132,143,154,165]
        def vector(label):
            return np.array([complex(float(t[label+"_real"]),float(t[label+"_imag"])) for t in subset])
        gap=vector("q")-vector("d")
        return gap,gap-vector("tangent")
    results=[]
    ref=("fine",0,1)
    for time in (10,20,30):
        for test,a,b in [("coarse",("fine",0,2),ref),("refine",ref,("fine",0,.5)),
                         ("walls",("fine",12,1),ref),("gravity",("base",0,1),ref),
                         ("box",("base",0,1),("wide",0,1))]:
            x,u=vectors(*a,time)
            y,v=vectors(*b,time)
            norm=np.linalg.norm
            results.append(dict(myr=time,test=test,gap_change=norm(x-y),nonlinear_change=norm(u-v),
                                reference_gap=norm(y),reference_nonlinear=norm(v)))
    out.mkdir()
    write_csv(out/"comparison.csv",results)

if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
