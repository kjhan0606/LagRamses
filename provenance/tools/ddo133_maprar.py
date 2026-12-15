"""Sensitivity of DDO 133 radial force and signed bends to mass deprojection."""
from pathlib import Path
import sys
import numpy as np
from ddo133_joint import selection,bends,label,family,GROUPS,R,RADII,M_PER_KPC
from ddo133_viewgrid import VIEWS,OFF,write_csv
from ddo133_mass import radial,ring_grid,NATIVE


def main(base,out):
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as data:
        np.testing.assert_array_equal(data["angles"],VIEWS)
        fields=data["planes"]
        stellar=float(data["stellar"])
    xy=ring_grid(256)[:,NATIVE]
    values=np.array([[radial(f,xy,32/512) for f in pair] for pair in fields])
    g,q=values.mean(axis=-1).transpose(1,0,2)
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as old:
        for m,z in zip(("g","q"),(g,q)):
            np.testing.assert_allclose(z[0],old[f"extended_robust_fine_{m}_mean"][1,NATIVE],rtol=1.e-10,atol=1.e-22)
    rows,allrows,closest=[],[],[]
    used=R>1.
    assert np.all(g[:,used]>0) and np.all(q[:,used]>0)
    for k,(di,dp) in enumerate(VIEWS):
        for j,a in enumerate(RADII):
            x,y=g[k,j],q[k,j]
            # Empirical relation is a descriptive reference, never the field solver.
            ref=x/(-np.expm1(-np.sqrt(x/1.2e-10))) if x>0 else None
            rows.append(dict(view=k,di=di,dpa=dp,ring=a,bar=x,qumond=y,
                bar_outward=sum(values[k,0,j]<=0),qumond_outward=sum(values[k,1,j]<=0),
                residual_dex=np.log10(y/ref) if ref and y>0 else None))
    for group,args in GROUPS.items():
        trip=selection(*args)
        qb=bends(trip,q)
        for name in ("nfw","dc14"):
            halos=np.stack([family(name,stellar,*off) for off in OFF])
            total=g[:,None,:]+halos[None,:,:]
            hb=bends(trip,total)
            gap=qb[:,None,:]-hb
            force=np.log10(q[:,None,used]/total[:,:,used])
            speed=np.sqrt(q[:,None,used]*R[used]*M_PER_KPC)/1.e3-np.sqrt(total[:,:,used]*R[used]*M_PER_KPC)/1.e3
            for k in range(9):
                for j,(ds,dc) in enumerate(OFF):
                    d=gap[k,j]
                    allrows.append(dict(group=group,family=name,view=k,ds=ds,dc=dc,
                        max_force_dex=max(abs(force[k,j])),max_speed_kms=max(abs(speed[k,j])),
                        max_bend_dex=max(abs(d)),**{label(z):v for z,v in zip(trip,d)}))
                for criterion,array in (("bend",gap),("force",force)):
                    best=np.abs(array[k]).max(axis=1).argmin()
                    d=gap[k,best]
                    closest.append(dict(group=group,family=name,view=k,criterion=criterion,
                        ds=OFF[best][0],dc=OFF[best][1],max_force_dex=max(abs(force[k,best])),
                        max_speed_kms=max(abs(speed[k,best])),max_bend_dex=max(abs(d)),
                        peak=label(trip[np.argmax(abs(d))]),q_shape_change=max(abs(qb[k]-qb[0]))))
    out.mkdir()
    write_csv(out/"rar.csv",rows)
    write_csv(out/"closest.csv",closest)
    for group in GROUPS:
        write_csv(out/(group+".csv"),[r for r in allrows if r["group"]==group])
    for group in GROUPS:
        for name in ("nfw","dc14"):
            for rule in ("force","bend"):
                subset=[r for r in closest if (r["group"],r["family"],r["criterion"])==(group,name,rule)]
                print(group,name,rule,*[tuple(round(f([r[key] for r in subset]),6) for f in (min,max))
                    for key in ("max_force_dex","max_speed_kms","max_bend_dex","q_shape_change")])


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
