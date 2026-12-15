"""Change only the force sampling in the 120 Myr DDO 133 comparison."""
import numpy as np
from pathlib import Path
import sys
from ddo133_duration import collect
from ddo133_tracer import (read,RESULTS,RINGS,grid,TASKS,evolve,KPC,DENSE,
                           sample,write_csv)

def run(base,out):
    parent=collect(base/"ddo133_standard120_1754160/products/rings.csv")
    if len(parent)!=72:
        raise ValueError("Incomplete time reference")
    row,=[z for z in read(RESULTS/"ddo133_gradient_1754035/products/slopes.csv")
          if z["gas"]=="robust" and z["profile"]=="pad2_deg2"]
    slope=np.polyfit(np.log(RINGS/132),[float(row[f"p{int(a)}"]) for a in RINGS],1)
    rows,checks,series=[],[],[]
    with np.load(base/"ddo133_gravity_refine_1754134/products/planes.npz") as z:
        labels,h=grid(float(z["extended_mass"]),TASKS[5][0],"assigned")
        j=labels.index(("dc14",-.15,-.11))
        for pad,step,n in ((0,1,128),(12,1,128),(0,.5,256)):
            a=np.arange(88-pad,186+pad+.01,step)
            di=np.searchsorted(DENSE,a)
            np.testing.assert_array_equal(DENSE[di],a)
            values={}
            for law,k,index in (("q","q",0),("d","g",j)):
                g,F=sample(z[k],a*KPC,32/1024)
                for amp in (0.,-.01,.01,1.):
                    for y,stats in evolve(a,n,g,F,h[index,di],slope,amp,12):
                        checks.append(dict(pad=pad,step=step,nphi=n,law=law,amp=amp,**stats))
                        values[law,amp,stats["myr"]]=y
            for time in range(10,121,10):
                def gap(amp):
                    return values["q",amp,time]-values["d",amp,time]
                def previous(mesh):
                    q,d,lin=parent[mesh,pad,step,time]
                    return q-d,q-d-lin
                ref,oldshift=previous("fine")
                full=gap(1.)
                lin=(gap(.01)-gap(-.01))/.02
                shift=full-lin
                for i,r in enumerate(RINGS):
                    q,d=[values[law,1.,time][i] for law in ("q","d")]
                    series.append(dict(mesh="ultra",pad=pad,step=step,nphi=n,myr=time,ring=r,
                        q_real=q.real,q_imag=q.imag,d_real=d.real,d_imag=d.imag,
                        tangent_real=lin[i].real,tangent_imag=lin[i].imag))
                for cut in (0,1):
                    def norm(v):
                        return np.linalg.norm(v[cut:6-cut])
                    prior=norm(ref-previous("base")[0]) if (pad,step)==(0,1) else None
                    rows.append(dict(myr=time,pad=pad,step=step,rings=6-2*cut,full=norm(full),
                        linear=norm(lin),shift=norm(shift),fraction=norm(shift)/norm(lin),
                        mesh_change=norm(full-ref),shift_change=norm(shift-oldshift),
                        previous_change=prior,ratio=norm(full-ref)/prior if prior else None))
            print("Complete",pad,step,flush=True)
    if (len(checks),len(series),len(rows))!=(288,216,72):
        raise ValueError("Incomplete refined evolution")
    out.mkdir()
    write_csv(out/"audit.csv",checks)
    write_csv(out/"rings.csv",series)
    write_csv(out/"comparison.csv",rows)

if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
