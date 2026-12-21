"""Response to the force law in a second region at native and common sampling."""
import json
from pathlib import Path
import numpy as np
import h5py
from peak_r2_response import split,verify
from peak_r2_gas import (A_INITIAL,TARGET,CHILD_BITS,grid_parent_coordinates,
                         centred,data,grid,physical_units,M_PER_KPC)

site = data(Path("site.json") if Path("site.json").is_file() else Path("q/site.json"))
assert site["original_xyz"] == {"q_PP":[244,168,81], "l_PP":[210,232,191]}[site["site"]]
centre = (np.array(site["original_xyz"])+site["shift_xyz"])%256
off = np.indices((5,5,5)).reshape(3,-1).T-2
points = centre+off[np.sum(off**2,axis=1)<=4]
assert len(points)==33
lookup = np.full((256,)*3,-1,dtype=np.int16)
lookup[tuple(points.T)] = np.arange(33)
size = len(points)*64**3
assert size==site["levels"]["14"]["inner_cells"]


def read_ic(b,lev):
    n = 2**(lev-8)
    values = []
    for field in ("refmap","deltab","velbx","velby","velbz"):
        arr,xyz = grid(Path(b,f"ic{lev}","ic_"+field),99,lev,box_mpc_h=100.,
                       omega_m=.315 if b=="l" else .0493017)
        cut = np.stack([arr.T[x:x+n,y:y+n,z:z+n] for x,y,z in points*n-xyz])
        assert cut.shape==(33,n,n,n) and np.isfinite(cut).all()
        if field=="refmap":
            assert (cut==1).all()
        else:
            values.append(cut.ravel())
    return np.array(values,dtype=float)


def reduce(x):
    return x.reshape(len(x),33,8,8,8,8,8,8).mean((3,5,7)).reshape(len(x),-1)


def inputs(b):
    original = read_ic(b,14)
    low = read_ic(b,11)
    error = np.sqrt(np.mean((reduce(original)-low)**2,axis=1)/np.var(low,axis=1))
    assert error.max()<1.e-4, error
    return original,error.tolist()


def output(b, *, directory=None, index=1, target=TARGET, step=None):
    path = Path(directory or b, f"output_{index:05d}/data_{index:05d}.h5")
    if step is None:
        step = 9 if b=="l" else 8
    with h5py.File(path) as h:
        attr = lambda k: np.asarray(h["header"].attrs[k]).item()
        np.testing.assert_allclose(attr("aexp"),target,rtol=1.e-10,atol=0)
        assert attr("nstep_coarse")== step
        om = attr("omega_m")
        np.testing.assert_allclose(om,.315 if b=="l" else .0493017,rtol=1.e-6,atol=0)
        fb = .04930169880390167/om if b=="l" else 1.
        units = physical_units(path,attr("aexp"),attr("boxlen_ini"),attr("h0"),om)
        vu = units.box_kpc*M_PER_KPC/units.time_seconds
        amr,hydro,gravity = (h[g+"/level_14"] for g in ("amr","hydro","gravity"))
        parent = grid_parent_coordinates(np.column_stack([amr[f"xg_{k}"][:] for k in (1,2,3)]),14)
        values = np.full((7,size),np.nan)
        seen = np.zeros(size,np.int32)
        for j in range(0,len(parent),32768):
            sl = slice(j*8,(j+32768)*8)
            cells = (2*parent[j:j+32768,None,:]+CHILD_BITS).reshape(-1,3)
            loc = lookup[tuple((cells//64).T)]
            use = loc>=0
            if not use.any():
                continue
            assert not amr["son_flag"][sl][use].any()
            dest = loc[use].astype(np.int64)*64**3+np.ravel_multi_index((cells[use]%64).T,(64,)*3)
            np.add.at(seen,dest,1)
            d = hydro["uold_1"][sl][use]
            assert d.min()>0
            values[0,dest] = d/fb-1.
            for k in (1,2,3):
                values[k,dest] = hydro[f"uold_{k+1}"][sl][use]/d*(vu/1000.)
                values[k+3,dest] = gravity[f"f_{k}"][sl][use]*(vu/units.time_seconds)
        assert (seen==1).all() and np.isfinite(values).all()
        return values,units.box_kpc/16384


def measure(arrays,ref,per):
    assert all(x.shape==(7,33*per) for x in arrays)
    def transform(a):
        if local:
            x = a.reshape(len(a),33,per)
            return (x-x.mean(axis=2,keepdims=True)).reshape(len(a),-1)
        return centred(a)
    result = {}
    for local,key in ((False,"full"),(True,"within")):
        out = result[key] = {}
        for name,s in (("density",slice(0,1)),("velocity_kms",slice(1,4)),("force_ms2",slice(4,7))):
            baseline = 0. if name=="force_ms2" else transform(ref[s])
            out[name] = split(*(transform(a[s]) for a in arrays),baseline)
    return result


if __name__ == "__main__":
    verify()
    x = np.arange(33*8**3,dtype=float).reshape(1,-1)
    np.testing.assert_array_equal(reduce(np.repeat(x.reshape(1,33,8,8,8),8,axis=2)
        .repeat(8,axis=3).repeat(8,axis=4)),x)
    ref,eq = inputs("q")
    l0,el = inputs("l")
    ref -= l0
    del l0
    ref[1:] *= A_INITIAL/TARGET
    fields,dx = zip(*(output(b) for b in "qnl"))
    np.testing.assert_allclose(dx,dx[0],rtol=1.e-7,atol=0)
    report = dict(dx_kpc=dx[0],original_xyz=site["original_xyz"],samples=size,
                  ic_error=dict(q=eq,l=el),l14=measure(fields,ref,64**3),
                  l11=measure([reduce(x) for x in fields],reduce(ref),8**3))
    print(json.dumps(report,indent=2,allow_nan=False))
