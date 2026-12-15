"""Deproject fixed DDO 133 photometry and HI flux before solving both gravity fields."""
import sys
from pathlib import Path
from multiprocessing import get_context
import numpy as np
from ddo133_maps import photometry,stellar,register,positions,radio,balanced
from ddo133_mass import measure
from ddo133_viewgrid import VIEWS,axes,INCLINATION_DEG,KPC,read,write_csv


def gravity(args):
    k,stars,gas=args
    fields,_=measure(stars,gas,"fine",None,"")
    print("field",k,flush=True)
    return np.stack([fields[m+"_plane"] for m in ("g","q")])


def main(base,images,out):
    p=photometry(images/"s4g")
    star=stellar(p)
    sky,mass,_,_=radio(images,"robust")
    jobs,rows=[],[]
    nodes=np.arange(44.,232.,11.)
    edges=np.r_[nodes-5.5,nodes[-1]+5.5]
    profiles=[]
    for k,(di,dp) in enumerate(VIEWS):
        rot=axes(INCLINATION_DEG+di,20+dp)
        def coords(source):
            return positions(source,p["p3"],rot)
        stars=sum(register(coords(s),m) for s,m in star)*(.3/.5)
        xy=coords(sky)
        r=np.hypot(*xy)
        m,report=balanced(r,mass,np.r_[0.,np.arange(16.5,r.max()+11.01,11.)])
        gas=register(xy,m)
        np.testing.assert_allclose(gas.sum(),mass.sum(),rtol=1.e-10)
        np.testing.assert_allclose(stars.sum(),sum(v.sum() for s,v in star)*.6,rtol=1.e-10)
        sigma=np.histogram(r,edges,weights=mass)[0]/(np.pi*np.diff((edges*KPC)**2))
        assert np.all(sigma>0)
        if k==0:
            ref=read(base/"ddo133_hiwalls_1754218/products/density.csv")
            np.testing.assert_allclose(sigma,[float(t["msun_kpc2"]) for t in ref],rtol=1e-10)
            with np.load("provenance/results/ddo133_maps_1753106/products/p3_20.npz") as saved:
                np.testing.assert_allclose(stars,saved["extended"]*.6,atol=1.e-8,rtol=1.e-11)
                np.testing.assert_allclose(gas,saved["robust"],atol=1.e-8,rtol=1.e-11)
        rows.append(dict(index=k,di=di,dpa=dp,stars=stars.sum(),gas=gas.sum(),
                         negative=report["removed_negative_fraction"],sigma_min=sigma.min()))
        profiles.append(sigma)
        jobs.append((k,stars,gas))
    with get_context("spawn").Pool(3,maxtasksperchild=1) as pool:
        planes=np.stack(pool.map(gravity,jobs,chunksize=1))
    with np.load(base/"ddo133_mass_1753409_5/products/planes.npz") as old:
        for j,m in enumerate(("g","q")):
            ref=old[f"extended_robust_fine_{m}_plane"]
            np.testing.assert_allclose(planes[0,j],ref,atol=1.e-22,rtol=1.e-10)
            for row,field in zip(rows,planes[:,j]):
                row[m+"_relative"]=np.linalg.norm(field-ref)/np.linalg.norm(ref)
    out.mkdir()
    write_csv(out/"maps.csv",rows)
    np.savez_compressed(out/"fields.npz",planes=planes,nodes=nodes,sigma=profiles,angles=VIEWS,
                        stellar=jobs[0][1].sum())


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
