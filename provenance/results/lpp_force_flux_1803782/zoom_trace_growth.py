"""Measure gas growth at fixed coordinates in an initially fully refined zoom region."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_trace_density import grid, traced


def initial(root, cells, level, box, omega):
    folder = root/f"ic{level}"
    options = dict(level=level, box_mpc_h=box, omega_m=omega)
    mask, origin = grid(folder/"ic_refmap",99,**options)
    rho, xyz = grid(folder/"ic_deltab",99,**options)
    np.testing.assert_array_equal(origin,xyz)
    delta = traced(mask,rho,origin,cells,width=2**(level-8))
    return np.maximum(1.+delta,.1).mean(axis=1), origin


def evolved(root, cells, box, omega, slot, output):
    lookup = np.full((256,)*3,-1,dtype=np.int32)
    lookup[tuple(cells.T)] = np.arange(len(cells))
    columns = np.zeros((len(cells),3))
    with h5py.File(root/f"output_{output}/data_{output}.h5","r") as snap:
        hdr = snap["header"].attrs
        attr = lambda key: np.asarray(hdr[key]).item()
        np.testing.assert_allclose([attr("boxlen_ini"),attr("omega_m"),attr("omega_b")],
                                   [box,omega,.0493017],rtol=2.e-6)
        assert attr("levelmin")==8 and attr("nboundary")==0 and attr("boxlen")==1
        epoch = attr("aexp")
        assert epoch>.01
        for lev in range(8,int(attr("nlevelmax"))+1):
            key=f"level_{lev}"
            if key not in snap["amr"]:
                continue
            amr, gas = snap["amr"][key],snap["hydro"][key]
            n = len(amr["xg_1"])
            for first in range(0,n,32768):
                end=min(n,first+32768)
                slab=slice(first*8,end*8)
                flags = amr["son_flag"][slab].reshape(-1,8)
                assert np.isin(flags,[0,1]).all()
                ig,child=np.nonzero(flags==0)
                if not len(ig):
                    continue
                coords=np.column_stack([amr[f"xg_{i}"][first:end] for i in (1,2,3)])
                parent=grid_parent_coordinates(coords,lev)
                base=(2*parent[ig]+CHILD_BITS[child])>>(lev-8)
                index = lookup[tuple(base.T)]
                use=index>=0
                if not use.any():
                    continue
                selected, ig, child = index[use],ig[use],child[use]
                rho,tag = [gas[f"uold_{v}"][slab].reshape(-1,8)[ig,child] for v in (1,slot)]
                assert np.isfinite(rho).all() and np.all(rho>0)
                frac=tag/rho
                assert np.all((frac>=-1.e-7)&(frac<=1+1.e-7))
                weight=8.**(8-lev)
                for j,values in enumerate((None,rho,tag)):
                    columns[:,j]+=np.bincount(selected,weights=values,minlength=len(cells))*weight
        fb=attr("omega_b")/attr("omega_m")
    np.testing.assert_array_equal(columns[:,0],np.ones(len(cells)))
    return epoch, columns[:,1]/fb, columns[:,2]/fb


def select(kind):
    trace_sizes = {"g434": 2196, "g451": 2015, "g470": 2334,
                   "g1059": 770, "g487": 2563, "g503": 4296}
    if kind in trace_sizes:
        points=np.loadtxt("points.txt")
        cells=np.floor(points*256).astype(int)
        np.testing.assert_allclose(points*256,cells+.5,rtol=0,atol=1.e-8)
        shift=json.loads(Path("regions.json").read_text())[kind]["shift"]
        expected = trace_sizes[kind]
        if cells.shape != (expected, 3) or np.any((cells < 0) | (cells >= 256)):
            raise ValueError(f"Invalid parent coordinates for {kind}")
        return (cells+shift)%256,12,25.
    assert kind in ("control", "control_z84", "control_z71")
    site=json.loads(Path("q/site.json").read_text())
    assert site["original_xyz"]==[244,168,81]
    offsets=np.indices((5,)*3).reshape(3,-1).T-2
    offsets=offsets[np.sum(offsets**2,axis=1)<=4]
    return (site["original_xyz"]+np.array(site["shift_xyz"])+offsets)%256,14,100.


def main(kind, output="00001"):
    target = kind.removesuffix("_resume")
    cells,level,box=select(target)
    assert np.unique(cells,axis=0).shape==cells.shape
    reference = None
    if kind in ("control_z84", "control_z71") or kind.endswith("_resume"):
        reference = np.genfromtxt("earlier.csv", delimiter=",", names=True)
        np.testing.assert_array_equal(cells, np.column_stack([reference[k] for k in ("ix", "iy", "iz")]))
        earlier = json.loads(Path("earlier.json").read_text())
        expected_sample = target if kind.endswith("_resume") else "control"
        assert earlier["sample"] == expected_sample and earlier["cells"] == len(cells)
    rows=[cells]
    results={}
    for model,om,slot in (("l",.315,18),("q",.0493017,19)):
        start,origin=initial(Path(model),cells,level,box,om)
        epoch,final,tag=evolved(Path(model),cells,box,om,slot,output)
        if model=="l":
            ref_epoch,ref_origin=epoch,origin
        else:
            np.testing.assert_allclose(epoch,ref_epoch,rtol=1.e-11,atol=0)
            np.testing.assert_array_equal(origin,ref_origin)
        rows.extend(x[:,None] for x in (start,final,tag))
        results[model]=dict(initial_density_over_mean=float(start.mean()),
            final_density_over_mean=float(final.mean()), fractional_gas_mass_change=final.sum()/start.sum()-1,
            rms_parent_density_change=np.sqrt(np.mean((final-start)**2)),
            final_mass_from_initial_refined_mask=tag.sum()/final.sum())
        if reference is not None:
            np.testing.assert_allclose(start, reference[f"{model}_initial"], atol=1.e-13, rtol=0)
            assert .01 < earlier["aexp"] < epoch
            previous = reference[f"{model}_final"]
            results[model].update(earlier_aexp=earlier["aexp"],
                mass_change_since_earlier=final.sum()/previous.sum()-1,
                parent_cells_gaining_gas=int(np.count_nonzero(final > previous)))
    np.savetxt("cells.csv",np.column_stack(rows),delimiter=",",comments="",
               header="ix,iy,iz,l_initial,l_final,l_final_tagged,q_initial,q_final,q_final_tagged",
               fmt=["%i"]*3+["%.16e"]*6)
    print(json.dumps(dict(sample=kind,cells=len(cells),parent_cell_cmpc_h=box/256,
        aexp=epoch,redshift=1/epoch-1,models=results,
        scope="Fixed Eulerian cells. The initial tracer covers the padded refined region."),
        indent=2,allow_nan=False))


if __name__=="__main__":
    main(*sys.argv[1:])
