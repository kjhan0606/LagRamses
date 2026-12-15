"""Constructive spherical halo test and joint parametric floor for DDO 133."""
from pathlib import Path
from itertools import product
import sys
import numpy as np
from ddo133_joint import R,RADII,M_PER_KPC,GROUPS,bends,family,selection
from ddo133_mass import DENSE,radial,ring_grid,NATIVE,write_csv,KPC
from ddo133_viewgrid import read,VIEWS
from ngc2403_external_halo import G

FACTOR=M_PER_KPC/1.e6/G
USED=R>1.
TRIP=selection(*GROUPS["broad"])


def compare(q,total):
    force=np.max(abs(np.log10(q[USED]/total[...,USED])),axis=-1)
    delta=bends(TRIP,q)-bends(TRIP,total)
    return force,np.max(abs(delta),axis=-1)


def shell(k,g,q,rows,summary):
    # M(<r) in solar masses from the difference of mean radial forces.
    r=KPC*DENSE
    knots=np.r_[0.,R]
    vol=4*np.pi/3*knots**3
    m=np.r_[0.,(q-g)[NATIVE]*R**2*FACTOR]
    density=np.diff(m)/np.diff(vol)
    for i,a in enumerate(RADII):
        rows.append(dict(view=k,arcsec=a,kpc=R[i],mass=m[i+1],shell_density=density[i]))
    # A constant density within each shell interpolates M linearly in volume.
    fitted=np.interp(4*np.pi/3*r**3,vol,m)
    total=g+fitted/(r**2*FACTOR)
    np.testing.assert_allclose(total[NATIVE],q[NATIVE],rtol=1e-12,atol=1e-23)
    f,b=compare(q[NATIVE],total[NATIVE])
    assert max(f,b)<1.e-12
    test=(r>R[USED][0])&(r<R[-1])&~np.isin(DENSE,RADII)
    assert test.sum()==189
    residual=np.log10(total[test]/q[test])
    assert np.all(np.isfinite(residual))
    dense=(q-g)*r**2*FACTOR
    band=(r>=R[USED][0])&(r<=R[-1])
    fine_density=np.diff(dense[band])/np.diff(4*np.pi/3*r[band]**3)
    summary.append(dict(view=k,min_density=density.min(),rising_shells=sum(np.diff(density)>0),
        fine_min_density=fine_density.min(),fine_negative=sum(fine_density<0),
        max_ring_dex=f,max_bend_dex=b,max_between_dex=max(abs(residual)),
        rms_between_dex=np.sqrt(np.mean(residual**2))))


def main(base,out):
    parent=base/"ddo133_maprar_1754558/products"
    old=read(parent/"rar.csv")
    prior=read(parent/"broad.csv")
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as data:
        stellar=float(data["stellar"])
        np.testing.assert_array_equal(data["angles"],VIEWS)
        fields=data["planes"]
    xy=ring_grid(256)
    rows,summary,front,choices=[],[],[],[]
    views=[]
    for k,pair in enumerate(fields):
        g,q=[radial(z,xy,32/512).mean(1) for z in pair]
        for a,name in ((g,"bar"),(q,"qumond")):
            ref=[float(t[name]) for t in old if int(t["view"])==k]
            np.testing.assert_allclose(a[NATIVE],ref,rtol=1.e-11,atol=1.e-23)
        shell(k,g,q,rows,summary)
        views.append((g[NATIVE],q[NATIVE]))
    offsets=np.array(list(product(np.linspace(-.15,.15,81),np.linspace(-.11,.11,81))))
    ii,jj=np.indices((81,81)).reshape(2,-1)
    for name in ("nfw","dc14"):
        halo=np.stack([family(name,stellar,*off) for off in offsets])
        for k,(g,q) in enumerate(views):
            f,b=compare(q,g+halo)
            for step in (20,2,1):
                ids=np.flatnonzero((ii%step==0)&(jj%step==0))
                if step==20:
                    ref=[t for t in prior if t["family"]==name and int(t["view"])==k]
                    for col,values in (("max_force_dex",f),("max_bend_dex",b)):
                        np.testing.assert_allclose(values[ids],[float(t[col]) for t in ref],atol=1.e-11,rtol=0)
                fm,bm=f[ids].min(),b[ids].min()
                loss=np.maximum(f/fm,b/bm)
                for goal,cost in (("force",f),("bend",b),("balanced",loss)):
                    j=ids[cost[ids].argmin()]
                    choices.append(dict(view=k,family=name,size=80//step+1,goal=goal,
                        ds=offsets[j,0],dc=offsets[j,1],force=f[j],bend=b[j],ratio=loss[j]))
            best=np.inf
            for j in np.lexsort((b,f)):
                if b[j]<best:
                    front.append(dict(view=k,family=name,ds=offsets[j,0],dc=offsets[j,1],force=f[j],bend=b[j]))
                    best=b[j]
    out.mkdir()
    for name,table in (("shells",rows),("summary",summary),("choices",choices),("frontier",front)):
        write_csv(out/(name+".csv"),table)
    for fam in ("nfw","dc14"):
        for n in (5,41,81):
            group=[r for r in choices if r["family"]==fam and r["size"]==n and r["goal"]=="balanced"]
            print(fam,n,*[(float(min(r[col] for r in group)),float(max(r[col] for r in group)))
                           for col in ("force","bend","ratio")])


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
