"""Compare physical fields at the same coordinates before and after a restart.

The stored gravity field is the field at output, prior to the next solve.
A spatial increment is the difference of two vectors on the same mesh.
Compute the restart error directly to avoid cancellation between norms.
"""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.ndimage import minimum_filter1d

from peak_common_increment import domain
from peak_zoom_curl import load_leaves
from ramses_snapshot_units import physical_units, M_PER_KPC


def common(inputs):
    low = np.max([x for _, _, x in inputs], axis=0)
    high = np.min([x+m.shape for _, m, x in inputs], axis=0)
    assert np.all(high>low)
    depth, fields = None, []
    for f, m, origin in inputs:
        region = tuple(slice(a,b) for a,b in zip(low-origin,high-origin))
        fields.append(f[(slice(None),)+region])
        d = domain(f,m)[region]
        depth = d.copy() if depth is None else np.minimum(depth,d)
    return (*fields, depth)


def compare_field(previous, continuous, split, depth, sep):
    """Use identical stencils in all three fields, also for the time difference."""
    totals = np.zeros((3,4))
    for axis in range(3 if sep else 1):
        length = depth.shape[axis]-sep
        assert length>0
        window = minimum_filter1d(depth,sep+1,axis=axis,mode="constant",cval=0) if sep else depth
        start = (sep+1)//2
        section = np.moveaxis(window,axis,0)[start:start+length]
        for i in range(0,length,8):
            last = min(length,i+8)
            sample = section[i:last]
            valid = sample>0
            if not valid.any():
                continue

            def values(f):
                w = np.moveaxis(f,axis+1,1)
                a = w[:,i:last][:,valid]
                if sep:
                    a = w[:,i+sep:last+sep][:,valid]-a
                assert np.isfinite(a).all()
                return a

            ref = values(continuous)
            d = sample[valid]
            squares = np.stack([np.sum(v*v,axis=0) for v in
                                (ref,ref-values(previous),values(split)-ref)])
            for row, cut in zip(totals,(1,3,6)):
                keep = d>=cut
                row[0] += keep.sum()
                row[1:] += squares[:,keep].sum(axis=1)
    out = {}
    for (count,norm,change,error),cut in zip(totals,(1,3,6)):
        assert count>0 and norm>0
        out[cut] = dict(count=int(count),rms=np.sqrt(norm/count),
                        change_rms=np.sqrt(change/count),error_rms=np.sqrt(error/count),
                        error_fraction=np.sqrt(error/norm),
                        error_over_change=np.sqrt(error/change) if change>0 else None)
    return out


def control():
    x,y,z = np.indices((21,23,26),dtype=float)
    f = np.array([x,y,z])
    mask = np.ones(x.shape,bool)
    mask[8,10,12] = False
    f[:,3,5,4] = np.nan
    offset=np.array([5,3,1])
    inputs=[(f[:,1:],mask[1:],offset+[1,0,0]),(2*f,mask,offset),(2.5*f,mask,offset)]
    a,b,c,d = common(inputs)
    for sep in (0,1,4):
        for cut,row in compare_field(a,b,c,d,sep).items():
            if not sep:
                count = (d>=cut).sum()
            else:
                count = 0
                for axis in range(3):
                    e=np.moveaxis(d,axis,0)
                    count+=np.logical_and.reduce([e[j:j+len(e)-sep]>=cut for j in range(sep+1)]).sum()
            assert count==row["count"]
            np.testing.assert_allclose([row["error_fraction"],row["error_over_change"]],[.25,.5])
        assert compare_field(a,b,b,d,sep)[1]["error_rms"]==0


def load(path, step, field, a):
    f,m,x,epoch = load_leaves("l",path,field=field,expected_epoch=a)
    with h5py.File(path) as h:
        def attr(name):
            return h["header"].attrs[name].item()
        assert attr("nstep_coarse")==step and m.any()
        units = physical_units(path,epoch,attr("boxlen_ini"),attr("h0"),attr("omega_m"))
    f *= units.box_kpc*M_PER_KPC/units.time_seconds/(1000 if field=="velocity" else units.time_seconds)
    return (f,m,x), dict(tagged=int(m.sum()),origin=x.tolist(),epoch=epoch,dx_pc=1000*units.box_kpc/16384)


def compare_zoom(files):
    out = {}
    for name,unit in [("gravity","m/s^2"),("velocity","km/s")]:
        data,info = [],[]
        for path,step,a in zip(files,[10,11,11],[.010080,.010084,.010084]):
            fields,meta=load(path,step,name,a)
            data.append(fields)
            info.append(meta)
        x,y,z,d=common(data)
        result = {sep:compare_field(x,y,z,d,sep) for sep in (0,1,4,16)}
        for cut, row in result[0].items():
            assert row["count"]==int((d>=cut).sum())
        if name=="gravity":
            out["snapshots"]=info
        else:
            assert out["snapshots"]==info
        out[name] = dict(unit=unit,by_separation=result)
        del data,fields,x,y,z,d
    out["particles"] = compare_particles(*files[1:])
    return out


def compare_particles(continuous, split):
    """Match every CDM particle by ID, not by MPI storage order."""
    with h5py.File(continuous) as left, h5py.File(split) as right:
        a,b = left["particles"],right["particles"]
        ids = a["identity"][:]
        n = len(ids)
        assert n == len(b["identity"]) == 49970817
        i = np.argsort(ids)
        sorted_ids = ids[i]
        assert np.all(sorted_ids[1:]>sorted_ids[:-1])
        del ids
        other = b["identity"][:]
        j = np.argsort(other)
        np.testing.assert_array_equal(sorted_ids,other[j])
        del sorted_ids,other
        np.testing.assert_array_equal(a["mass"][:][i],b["mass"][:][j])
        levels = int(np.count_nonzero(a["levelp"][:][i]!=b["levelp"][:][j]))
        h = left["header"].attrs
        units = physical_units(continuous,h["aexp"].item(),h["boxlen_ini"].item(),
                               h["h0"].item(),h["omega_m"].item())
        results = dict(particles=n,changed_levels=levels)
        for key,name,scale in (("x","position_pc",1000*units.box_kpc),
                               ("v","velocity_kms",units.box_kpc*M_PER_KPC/units.time_seconds/1000)):
            square = np.zeros(n)
            for dim in (1,2,3):
                field=f"{key}_{dim}"
                d = a[field][:][i]-b[field][:][j]
                if key=="x":
                    d -= np.rint(d)
                assert np.isfinite(d).all()
                square += d*d
            results[name] = dict(rms=scale*np.sqrt(square.mean()),max=scale*np.sqrt(square.max()),
                                 changed=int(np.count_nonzero(square)))
        return results


if __name__=="__main__":
    control()
    if sys.argv[1:] == ["test"]:
        print("PASS offset, missing cell, full segments, measured and zero restart errors")
    else:
        assert len(sys.argv)==4
        print(json.dumps(compare_zoom(list(map(Path,sys.argv[1:]))),indent=2,allow_nan=False))
