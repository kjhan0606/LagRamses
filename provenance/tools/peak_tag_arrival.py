"""Exterior-labelled gas flux estimates through fixed apertures in the z=9 parent."""
import csv
import json
from itertools import product
from pathlib import Path
import sys

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates

N = 256
CENTER = np.array([15,226,88])
HALF = 13
AXES = ("+x","-x","+y","-y","+z","-z")


def load_local(root):
    cube = np.full((2*HALF+1,)*3+(5,),np.nan)
    with h5py.File(root/"output_00001/data_00001.h5") as f:
        np.testing.assert_allclose(f["header"].attrs["aexp"],.10003091600664463,rtol=1e-10)
        grid=f["amr/level_8"]
        gas=f["hydro/level_8"]
        assert grid["son_flag"].shape==(N**3,)
        for start in range(0,(N//2)**3,16384):
            stop=min(start+16384,(N//2)**3)
            xyz=np.column_stack([grid[f"xg_{a}"][start:stop] for a in (1,2,3)])
            parent=grid_parent_coordinates(xyz,8)
            delta=((2*parent[:,None,:]+CHILD_BITS-CENTER+128)%N)-128
            keep=np.all(abs(delta)<=HALF,axis=-1).ravel()
            if not np.any(keep):
                continue
            sl=slice(8*start,8*stop)
            assert not np.any(grid["son_flag"][sl][keep])
            dest=tuple((delta.reshape(-1,3)[keep]+HALF).T)
            assert np.isnan(cube[dest]).all()
            cube[dest]=np.column_stack([gas[f"uold_{k}"][sl][keep] for k in (1,2,3,4,18)])
    assert np.isfinite(cube).all() and cube[...,0].min()>0
    assert np.all((cube[...,4]>=0)&(cube[...,4]<=cube[...,0]))
    return cube


def faces(radius):
    points=np.array(list(product(range(-radius,radius+1),repeat=3)))
    inside=points[(points*points).sum(1)<=radius**2]
    groups=[]
    for axis,sign in product(range(3),(1,-1)):
        neighbor=inside.copy()
        neighbor[:,axis]+=sign
        outside=(neighbor*neighbor).sum(1)>radius**2
        groups.append((axis,sign,inside[outside],neighbor[outside]))
    return inside,groups


def flux(cube,radius):
    inside,groups=faces(radius)
    cells=cube[tuple((inside+HALF).T)]
    bulk=cells[:,1:4].sum(0)/cells[:,0].sum()
    results=[]
    for frame,velocity in (("fixed",np.zeros(3)),("comoving_with_gas",bulk)):
        for method in ("average_current","upwind"):
            rates=np.zeros((6,2,2))   # angular cone, inward/outward, interior/exterior origin
            nfaces=0
            for axis,sign,p,q in groups:
                a,b=[cube[tuple((t+HALF).T)] for t in (p,q)]
                ua,ub=[sign*(t[:,1+axis]/t[:,0]-velocity[axis]) for t in (a,b)]
                ma,mb=[np.column_stack((t[:,4], t[:,0]-t[:,4])) for t in (a,b)]
                if method=="upwind":
                    u=(ua+ub)/2
                    current=np.where(u[:,None]>=0,ma,mb)*u[:,None]
                else:
                    current=(ma*ua[:,None]+mb*ub[:,None])/2
                mid=(p+q)/2
                dominant=(abs(mid)==abs(mid).max(1)[:,None])
                weights=dominant/dominant.sum(1)[:,None]
                for k in range(3):
                    for side,s in enumerate((1,-1)):
                        w=weights[:,k]*(s*mid[:,k]>0)
                        rates[2*k+side,0]+=w@np.maximum(-current,0)
                        rates[2*k+side,1]+=w@np.maximum(current,0)
                nfaces+=len(q)
            results.append((frame,method,rates,nfaces))
    return cells,results


def test_flux():
    v=np.indices((2*HALF+1,)*3).transpose(1,2,3,0)-HALF
    mock=np.ones(v.shape[:3]+(5,))
    mock[...,1:4]=-v
    mock[...,4]=.3
    for _,_,rates,_ in flux(mock,4)[1]:
        np.testing.assert_allclose(rates[:,1],0,atol=1e-12)
        np.testing.assert_allclose(rates[:,0,1]/rates[:,0,1].sum(),np.full(6,1/6))
        np.testing.assert_allclose(rates[:,0,0]/rates[:,0].sum(1),.3)
    mock[...,1:4]=[1.,0.,0.]
    for frame,_,rates,_ in flux(mock,4)[1]:
        if frame=="fixed":
            np.testing.assert_allclose(rates[:,0].sum(0),rates[:,1].sum(0))
            assert rates[1,0,1]>rates[0,0,1]
        else:
            assert not rates.any()


def main(root):
    test_flux()
    data=load_local(root)
    meta=json.loads((root/"summary.json").read_text())
    target,=[t for t in meta["sites"] if t["xyz"]==CENTER.tolist()]
    rows=[]
    for radius in (2,4,8,12):
        cells,measurements=flux(data,radius)
        mass=cells[:,0].sum()
        p=cells[:,4].sum()/mass
        old=[r for r in target["radii"] if r["radius_cells"]==radius]
        if old:
            np.testing.assert_allclose([p,mass/N**3],[old[0]["origin_fraction"],old[0]["gas_mass"]],rtol=1e-10)
        for frame,method,rates,nfaces in measurements:
            inflow=rates[:,0,1].sum()
            assert inflow>0
            for i,name in enumerate(AXES):
                rows.append(dict(radius=radius,frame=frame,method=method,cone=name,faces=nfaces,
                                 inside_origin_fraction=p,inner_origin_in=rates[i,0,0],
                                 outer_origin_in=rates[i,0,1],inner_origin_out=rates[i,1,0],
                                 outer_origin_out=rates[i,1,1],outer_inflow_share=rates[i,0,1]/inflow))
    with Path("sectors.csv").open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__=="__main__":
    main(Path(sys.argv[1]))
