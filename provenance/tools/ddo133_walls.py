"""Move each wall of the DDO 133 isothermal annulus independently."""
from pathlib import Path
import sys
import numpy as np
from ddo133_tracer import read,RESULTS,RINGS,grid,TASKS,evolve,KPC,DENSE,sample,write_csv

base,out=map(Path,sys.argv[1:3])
p,=[t for t in read(RESULTS/"ddo133_gradient_1754035/products/slopes.csv")
    if t["gas"]=="robust" and t["profile"]=="pad2_deg2"]
fit=np.polyfit(np.log(RINGS/132),[float(p[f"p{int(a)}"]) for a in RINGS],1)
old=read(base/"ddo133_faces_1754164/products/rings.csv")
if len(sys.argv)==4:
    from ddo133_hiwalls import smooth
    width=float(sys.argv[3])
    assert width in (11.,16.5)
    path=base/"ddo133_hiwalls_1754207/products"
    measured=read(path/"density.csv")
    radii,density=[np.array([float(r[k]) for r in measured]) for k in ("arcsec","msun_kpc2")]
    np.testing.assert_array_equal(radii,np.arange(44.,232.,11.))
    fit=smooth(radii,density,width)
    old=[r for r in read(path/"rings.csv") if float(r["width"])==width]
rows,series,changes,replay=[],[],[],[]
vectors={}
pads=(0,12,24)
with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
    labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
    j=labels.index(("dc14",-.15,-.11))
    for i in pads:
        for o in pads:
            a=np.arange(88.-i,187.+o)
            di=np.searchsorted(DENSE,a)
            np.testing.assert_array_equal(DENSE[di],a)
            for law,m,ix in (("q","q",0),("d","g",j)):
                mono,F=sample(data[f"extended_robust_fine_{m}_plane"],a*KPC,32/512)
                for v,stats in evolve(a,128,mono,F,h[ix,di],fit,1.,12,True,min_steps=60):
                    t=stats["myr"]
                    if stats["steps"]!=6*t or stats["depth"]!=0 or not np.isfinite(v).all():
                        raise ValueError("Unmatched integration")
                    rows.append(dict(inner=88-i,outer=186+o,law=law,**stats))
                    vectors[i,o,law,t]=v
                    for ring,z in zip(RINGS,v,strict=True):
                        series.append(dict(inner=88-i,outer=186+o,law=law,myr=t,ring=ring,real=z.real,imag=z.imag))
            print("done",88-i,186+o,flush=True)

for t in range(10,121,10):
    def gap(i,o):
        return vectors[i,o,"q",t]-vectors[i,o,"d",t]
    for i in pads:
        prior=[r for r in old if int(r["myr"])==t and int(r["pad"])==i]
        np.testing.assert_array_equal([float(r["ring"]) for r in prior],RINGS)
        x=np.array([complex(float(r["real"]),float(r["imag"])) for r in prior])
        replay.append(dict(myr=t,pad=i,timestep_change=np.linalg.norm(gap(i,i)-x)))
    for lo,hi in ((0,12),(12,24),(0,24)):
        for law in ("q","d","gap"):
            def vec(i,o):
                return gap(i,o) if law=="gap" else vectors[i,o,law,t]
            ref=vec(lo,lo)
            inside=vec(hi,lo)-ref
            outside=vec(lo,hi)-ref
            total=vec(hi,hi)-ref
            interaction=total-inside-outside
            np.testing.assert_allclose(interaction,vec(hi,hi)-vec(hi,lo)-vec(lo,hi)+ref,atol=1.e-13,rtol=0)
            for cut in (0,1):
                def norm(x):
                    return np.linalg.norm(x[cut:6-cut])
                changes.append(dict(myr=t,lo=lo,hi=hi,law=law,rings=6-2*cut,inner=norm(inside),
                    outer=norm(outside),both=norm(total),interaction=norm(interaction),
                    inner_at_far_outer=norm(total-outside),outer_at_far_inner=norm(total-inside)))
assert (len(rows),len(series),len(changes),len(replay))==(216,1296,216,36)
out.mkdir()
for name,table in (("audit",rows),("rings",series),("changes",changes),("timestep",replay)):
    write_csv(out/(name+".csv"),table)
print("largest time change",max(z["timestep_change"] for z in replay))
for name in ("mass_error","angular_error"):
    print(name,max(z[name] for z in rows))
