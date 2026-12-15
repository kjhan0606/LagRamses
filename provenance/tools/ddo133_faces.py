"""Isolate and compare the outer-domain tracer instability at fixed resolution."""
from pathlib import Path
import sys
import numpy as np
from ddo133_tracer import (read,RESULTS,RINGS,grid,TASKS,evolve,KPC,DENSE,sample,write_csv)


def main(base,out):
    p,=[t for t in read(RESULTS/"ddo133_gradient_1754035/products/slopes.csv")
        if t["gas"]=="robust" and t["profile"]=="pad2_deg2"]
    fit=np.polyfit(np.log(RINGS/132),[float(p[f"p{int(a)}"]) for a in RINGS],1)
    rows,issues,vectors=[],[],{}
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        j=labels.index(("dc14",-.15,-.11))
        for pad in (24,12,0):
            a=np.arange(88.-pad,187.+pad)
            di=np.searchsorted(DENSE,a)
            np.testing.assert_array_equal(DENSE[di],a)
            for law,m,ix in (("q","q",0),("d","g",j)):
                mono,F=sample(data[f"extended_robust_fine_{m}_plane"],a*KPC,32/512)
                for face,amp in [(True,0.),(True,1.),(False,1.)]:
                    try:
                        for v,stats in evolve(a,128,mono,F,h[ix,di],fit,amp,12,face):
                            rows.append(dict(pad=pad,law=law,face=face,amp=amp,**stats))
                            if amp:
                                vectors[pad,law,face,stats["myr"]]=v
                    except RuntimeError as e:
                        if face or pad!=24 or not str(e).startswith("CFL failure"):
                            raise
                        issues.append(dict(law=law,pad=pad,reason=str(e)))
    assert issues
    series,changes=[],[]
    for t in range(10,121,10):
        def gap(pad,face):
            return vectors[pad,"q",face,t]-vectors[pad,"d",face,t]
        for pad in (0,12,24):
            y=gap(pad,True)
            for a,z in zip(RINGS,y):
                series.append(dict(myr=t,pad=pad,ring=a,real=z.real,imag=z.imag))
            old=all((pad,m,False,t) in vectors for m in ("q","d"))
            norm=np.linalg.norm
            changes.append(dict(myr=t,pad=pad,gap=norm(y),
                scheme=norm(y-gap(pad,False)) if old else None,
                wall=norm(y-gap(pad-12,True)) if pad else None,
                inner=norm((y-gap(pad-12,True))[1:-1]) if pad else None))
    out.mkdir()
    for name,table in (("audit",rows),("failures",issues),("rings",series),("changes",changes)):
        write_csv(out/(name+".csv"),table)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
