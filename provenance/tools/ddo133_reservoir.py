"""Compare closed radial boundaries with equilibrium reservoirs at matched time steps."""
from pathlib import Path
import sys
import numpy as np
from ddo133_hiwalls import smooth,measure
from ddo133_tracer import (read,RINGS,grid,TASKS,evolve,KPC,DENSE,sample,write_csv)


def main(base,images,out):
    nodes,sigma=measure(images)
    ref=base/"ddo133_hiwalls_1754218/products"
    old=read(ref/"rings.csv")
    np.testing.assert_allclose(sigma,[float(t["msun_kpc2"]) for t in read(ref/"density.csv")],rtol=1.e-12)
    audit,rows,summary=[],[],[]
    values={}
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        j=labels.index(("dc14",-.15,-.11))
        for width in (11.,16.5):
            fit=smooth(nodes,sigma,width)
            for pad in (0,12,24):
                a=np.arange(88.-pad,187.+pad)
                di=np.searchsorted(DENSE,a)
                np.testing.assert_array_equal(DENSE[di],a)
                for law,m,ix in (("q","q",0),("d","g",j)):
                    mono,F=sample(data[f"extended_robust_fine_{m}_plane"],a*KPC,32/512)
                    for op,amp in ((True,0.),(True,1.),(False,1.)):
                        for v,s in evolve(a,128,mono,F,h[ix,di],fit,amp,12,True,min_steps=60,reservoir=op):
                            t=s["myr"]
                            assert s["steps"]==6*t and s["depth"]==0
                            if not op or not amp:
                                assert abs(s["mass_exchange"])+abs(s["angular_exchange"])<1.e-10
                            audit.append(dict(width=width,pad=pad,law=law,open_boundary=op,amp=amp,**s))
                            if amp:
                                values[width,pad,op,t,law]=v
    norm=np.linalg.norm
    for w in (11.,16.5):
        for t in range(10,121,10):
            def gap(p,op):
                return values[w,p,op,t,"q"]-values[w,p,op,t,"d"]
            for p in (0,12,24):
                x,y=gap(p,False),gap(p,True)
                prior=[z for z in old if int(z["myr"])==t and int(z["pad"])==p and float(z["width"])==w]
                np.testing.assert_array_equal([float(z["ring"]) for z in prior],RINGS)
                z=np.array([complex(float(l["real"]),float(l["imag"])) for l in prior])
                summary.append(dict(width=w,myr=t,pad=p,closed=norm(x),opened=norm(y),
                    boundary=norm(y-x),inner=norm((y-x)[1:-1]),step=norm(x-z),
                    closed_move=norm(x-gap(p-12,False)) if p else None,
                    open_move=norm(y-gap(p-12,True)) if p else None))
                for k,r in enumerate(RINGS):
                    rows.append(dict(width=w,myr=t,pad=p,ring=r,closed_real=x[k].real,closed_imag=x[k].imag,
                                     open_real=y[k].real,open_imag=y[k].imag))
    assert len(audit)==432 and len(rows)==432
    out.mkdir()
    for name,table in (("audit",audit),("rings",rows),("changes",summary)):
        write_csv(out/(name+".csv"),table)
    for key in ("mass_error","angular_error","mass_exchange","angular_exchange"):
        print(key,max(abs(s[key]) for s in audit))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
