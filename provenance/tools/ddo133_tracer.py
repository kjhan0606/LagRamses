"""Short-time nonlinear isothermal tracer disc in prescribed DDO 133 gravity."""
from pathlib import Path
import sys
import numpy as np
from ddo133_gradient import read, RESULTS, TASKS, grid, MESHES, write_csv
from ddo133_mass import KPC, DENSE
from ddo133_fourfold import SINE
from ddo133_phase import sample, RINGS

from functools import partial
from rar_annulus import CS, MYR, evolve as evolve_annulus

evolve = partial(evolve_annulus, KPC=KPC, SINE=SINE, RINGS=RINGS)


def run(base,out,blocks=3,extra=()):
    p,=[t for t in read(RESULTS/"ddo133_gradient_1754035/products/slopes.csv")
        if t["gas"]=="robust" and t["profile"]=="pad2_deg2"]
    fit=np.polyfit(np.log(RINGS/132),[float(p[f"p{int(a)}"]) for a in RINGS],1)
    audit,rows,summary,split=[],[],[],[]
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        j=labels.index(("dc14",-.15,-.11))
        for mesh,pad,da,n in [("fine",0,2,64),("fine",0,1,128),("fine",0,.5,256),
                              ("fine",12,1,128),("base",0,1,128),("wide",0,1,128),*extra]:
            box,cells=MESHES[mesh]
            a=np.arange(88-pad,186+pad+.01,da)
            di=np.searchsorted(DENSE,a)
            np.testing.assert_array_equal(a,DENSE[di])
            values={}
            for law,m,index in [("qumond","q",0),("dc14","g",j)]:
                mono,F=sample(data[f"extended_robust_{mesh}_{m}_plane"],a*KPC,box/cells)
                for amp in (0.,-.01,.01,1.):
                    for v,stats in evolve(a,n,mono,F,h[index,di],fit,amp,blocks):
                        meta=dict(mesh=mesh,pad=pad,step=da,nphi=n,myr=stats["myr"])
                        audit.append(dict(**meta,law=law,amp=amp,**{k:x for k,x in stats.items() if k!="myr"}))
                        values[law,amp,stats["myr"]]=v
            # On a forced disc, folding halo gravity into the monopole must
            # reproduce the split-source result. An equilibrium test alone
            # cannot expose an omitted source proportional to delta density.
            total=mono+h[j,di]/(a*KPC)
            for replay,stats in evolve(a,n,total,F,np.zeros_like(total),fit,1.,blocks):
                original=values["dc14",1.,stats["myr"]]
                np.testing.assert_allclose(replay,original,rtol=0,atol=1.e-10)
                if stats["max_fraction"]<=1.000001 or not np.any(abs(original)>1.e-6):
                    raise ValueError("Inactive perturbation in gravity split test")
                split.append(dict(mesh=mesh,pad=pad,step=da,nphi=n,myr=stats["myr"],
                                  peak_difference=max(abs(original-replay))))
            for time in range(10,10*blocks+1,10):
                meta=dict(mesh=mesh,pad=pad,step=da,nphi=n,myr=time)
                def gap(amp):
                    return values["qumond",amp,time]-values["dc14",amp,time]
                linear=(gap(.01)-gap(-.01))/.02
                full=gap(1.)
                norm=np.linalg.norm
                summary.append(dict(**meta,linear=norm(linear),full=norm(full),
                    shift=norm(full-linear),relative=norm(full-linear)/norm(linear)))
                for i,ring in enumerate(RINGS):
                    q,d=[values[law,1.,time][i] for law in ("qumond","dc14")]
                    rows.append(dict(**meta,ring=ring,q_real=q.real,q_imag=q.imag,d_real=d.real,d_imag=d.imag,
                                     tangent_real=linear[i].real,tangent_imag=linear[i].imag))
    assert len(split)==(6+len(extra))*blocks
    out.mkdir()
    write_csv(out/"split.csv",split)
    write_csv(out/"audit.csv",audit)
    write_csv(out/"rings.csv",rows)
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
