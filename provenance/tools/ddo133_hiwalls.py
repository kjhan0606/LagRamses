"""Replace extrapolated tracer densities with directly measured H I annuli."""
from pathlib import Path
import json
import sys
import numpy as np
from astropy.coordinates import SkyCoord
from ddo133_gradient import radio,LIGHT,axes,positions,INCLINATION_DEG
from ddo133_tracer import (read,RESULTS,RINGS,grid,TASKS,evolve,KPC,DENSE,sample,write_csv,CS)


def measure(images):
    origin=SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    sky,mass,_,_=radio(images,"robust")
    r=np.hypot(*positions(sky,origin,axes(INCLINATION_DEG,20)))
    nodes=np.arange(44.,232.,11.)
    edges=np.r_[nodes-5.5,nodes[-1]+5.5]
    area=np.pi*np.diff((edges*KPC)**2)
    sigma=np.histogram(r,edges,weights=mass)[0]/area
    assert np.all(sigma>0)
    ref=[t for t in read(RESULTS/"ddo133_gradient_1754035/products/annuli.csv") if t["gas"]=="robust"]
    np.testing.assert_allclose(sigma[4:14],[float(t["sigma_msun_kpc2"]) for t in ref],rtol=1.e-10)
    return nodes,sigma


def smooth(nodes,sigma,width):
    def evaluate(r):
        u=(nodes-r)/width
        w=np.exp(-.5*u*u)
        w/=w.sum(axis=-1,keepdims=True)
        logd=(w*np.log(sigma)).sum(axis=-1,keepdims=True)
        slope=-r*(w*u*(np.log(sigma)-logd)).sum(axis=-1,keepdims=True)/width
        return logd,slope
    norm=evaluate(np.array([[132.]]))[0]
    def profile(r):
        y,s=evaluate(r)
        return np.exp(y-norm),s
    x=np.arange(64.,211.)[:,None]
    step=1.e-5
    delta=np.log(profile(x*np.exp(-step))[0])-np.log(profile(x*np.exp(step))[0])
    np.testing.assert_allclose(delta/(2*step),profile(x)[1],atol=1.e-7,rtol=1.e-7)
    return profile


def main(base,images,out):
    nodes,sigma=measure(images)
    out.mkdir()
    write_csv(out/"density.csv",[dict(arcsec=a,msun_kpc2=d) for a,d in zip(nodes,sigma)])
    old=read(RESULTS/"ddo133_faces_1754164/products/rings.csv")
    vals={}
    for t in old:
        vals.setdefault((0,int(t["pad"]),int(t["myr"])),[]).append(complex(float(t["real"]),float(t["imag"])))
    for k in vals:
        vals[k]=np.array(vals[k])
        assert len(vals[k])==6
    profiles,audit,rows,summary=[],[],[],[]
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as data:
        labels,h=grid(float(data["extended_mass"]),TASKS[5][0],"assigned")
        j=labels.index(("dc14",-.15,-.11))
        for width in (11.,16.5):
            fit=smooth(nodes,sigma,width)
            for pad in (24,12,0):
                a=np.arange(88.-pad,187.+pad)
                di=np.searchsorted(DENSE,a)
                np.testing.assert_array_equal(DENSE[di],a)
                for law,m,ix in (("q","q",0),("d","g",j)):
                    mono,F=sample(data[f"extended_robust_fine_{m}_plane"],a*KPC,32/512)
                    if pad==24:
                        rho,slope=fit(a[:,None])
                        v2=mono*a*KPC+h[ix,di]-CS**2*slope[:,0]
                        for z,d,p,s in zip(a,rho[:,0],slope[:,0],v2):
                            profiles.append(dict(width=width,law=law,arcsec=z,relative=d,slope=p,v2=s))
                    for amp in (0.,1.):
                        for v,stats in evolve(a,128,mono,F,h[ix,di],fit,amp,12,True):
                            audit.append(dict(width=width,pad=pad,law=law,amp=amp,**stats))
                            if amp:
                                key=(width,pad,stats["myr"])
                                if law=="q":
                                    vals[key]=v
                                else:
                                    vals[key]=vals[key]-v
    norm=np.linalg.norm
    for t in range(10,121,10):
        for pad in (0,12,24):
            for w in (0,11.,16.5):
                y=vals[w,pad,t]
                delta=y-vals[w,pad-12,t] if pad else None
                summary.append(dict(myr=t,pad=pad,width=w,gap=norm(y),
                    wall=norm(delta) if pad else None,inner=norm(delta[1:-1]) if pad else None,
                    profile=norm(y-vals[0,pad,t]),smoothing=norm(y-vals[11.,pad,t])))
                for ring,x in zip(RINGS,y):
                    rows.append(dict(myr=t,pad=pad,width=w,ring=ring,real=x.real,imag=x.imag))
    assert len(audit)==288 and len(summary)==108
    assert len(profiles)==588
    write_csv(out/"profiles.csv",profiles)
    for name,table in (("audit",audit),("rings",rows),("changes",summary)):
        write_csv(out/(name+".csv"),table)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
