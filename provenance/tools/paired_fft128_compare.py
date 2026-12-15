"""Compare common Fourier bands from three initial-cutoff-15 gas hierarchies."""
from pathlib import Path
import csv
import json
import sys

import numpy as np


def spectrum(cube,n):
    if cube.shape!=(n,)*3 or not np.isfinite(cube).all() or np.min(cube)<=0:
        raise ValueError("Incomplete density cube")
    r=n//32
    avg=cube.reshape(32,r,32,r,32,r).mean((1,3,5))
    np.testing.assert_allclose(avg.mean(),1.,rtol=0.,atol=5.e-12)
    delta=avg/avg.mean()-1.
    result=np.fft.fftn(delta,norm="forward")
    # Cross-check a different reduction order and mean subtraction.
    a=cube
    while len(a)>32:
        for axis in range(3):
            k=np.arange(0,a.shape[axis],2)
            a=.5*(a.take(k,axis)+a.take(k+1,axis))
    np.testing.assert_allclose(np.fft.fftn((a-a.mean())/a.mean())/a.size,
                               result,rtol=1.e-11,atol=2.e-15)
    np.testing.assert_allclose(np.vdot(result,result).real,np.mean(delta**2),rtol=2.e-13,atol=0.)
    return result


def old(path,n):
    with np.load(path/f"extended_{n}.npz") as data:
        return data["clock"],[spectrum(data[key],n) for key in ("initial","newtonian","qumond")]


def paired(path,n,clock):
    values=[]
    for branch in ("newtonian","qumond"):
        with np.load(path/branch/"density.npz") as data:
            np.testing.assert_array_equal(clock,data["clock"])
            if not values:
                init=data["initial"]
                values.append(spectrum(init,n))
            np.testing.assert_array_equal(init,data["initial"])
            values.append(spectrum(data["final"],n))
    return values


def contrast(v):
    initial,neu,qum=v
    return dict(initial=initial,newtonian=neu,qumond=qum,
                growth_newtonian=neu-initial,growth_qumond=qum-initial,D=qum-neu)


def compare(x,y):
    """Report unnormalised distances and relative errors using the finer reference y."""
    norm=np.linalg.norm
    d=norm(x-y)
    if not np.isfinite(d) or min(norm(x),norm(y))<=0:
        raise ValueError("Undefined endpoint metric")
    return dict(distance=d,relative=d/norm(y),coarse=norm(x),fine=norm(y),
                cosine=np.vdot(y,x).real/(norm(x)*norm(y)))


def measure(archive,medium,fine):
    clock,coarse=old(archive,32)
    t,original=old(archive,64)
    np.testing.assert_array_equal(t,clock)
    if clock.shape!=(69,4) or not np.all(np.diff(clock,axis=0)>0):
        raise ValueError("Invalid shared clock")
    mid=paired(medium,64,clock)
    np.testing.assert_array_equal(mid[0],original[0])
    high=paired(fine,128,clock)
    r,o,m,h=map(contrast,(coarse,original,mid,high))
    with (archive/"endpoint.csv").open() as stream:
        ref={row["band"]:float(row["relative"]) for row in csv.DictReader(stream)
             if row["base"]=="64" and row["pair"]=="mesh32_vs_mesh64"}
    k=np.rint(np.fft.fftfreq(32)*32).astype(int)**2
    k2=k[:,None,None]+k[None,:,None]+k[None,None,:]
    rows=[]
    for lo,hi,count in ((0,7,1418),(7,10,2750),(10,15,9978),(7,15,12728)):
        mask=(lo**2<k2)&(k2<=hi**2)
        if mask.sum()!=count:
            raise ValueError("Incorrect shell membership")
        label=f"{lo}_{hi}"
        baseline=compare(r["D"][mask],o["D"][mask])["relative"]
        np.testing.assert_allclose(baseline,ref[label],atol=2.e-12,rtol=1.e-9)
        for quantity in r:
            a,b,c,d=[item[quantity][mask] for item in (r,o,m,h)]
            row=dict(band=label,count=count,quantity=quantity)
            for tag,x,y in (("mesh32_64",a,b),("solver64",b,c),("mesh64_128",c,d)):
                row.update({tag+"_"+key:val for key,val in compare(x,y).items()})
            row["change_in_distance"]=row["mesh64_128_distance"]/row["mesh32_64_distance"] if row["mesh32_64_distance"]>0 else None
            rows.append(row)
    with Path("bands.csv").open("x") as stream:
        out=csv.DictWriter(stream,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    print(json.dumps(dict(z=1./clock[-1,1]-1.,steps=68,
                     difference=[row for row in rows if row["quantity"]=="D"]),indent=2,allow_nan=False))


if __name__=="__main__":
    measure(*map(Path,sys.argv[1:]))
