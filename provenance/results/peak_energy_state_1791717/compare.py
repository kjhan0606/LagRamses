"""Measure changes between pre-fix and post-fix restarts of one HDF5 state."""
import json
import sys

import h5py
import numpy as np


def compare(groups, field, orders, width):
    x, y = (g[field][:].reshape(-1,width)[o] for g,o in zip(groups,orders))
    assert x.shape==y.shape and np.isfinite(x).all() and np.isfinite(y).all()
    if x.dtype.kind in "iu":
        np.testing.assert_array_equal(x,y)
        return {"count": x.size, "changed": 0}
    diff = y-x
    if field in ("x_1","x_2","x_3"):
        diff -= np.rint(diff)
    return dict(count=x.size, changed=int(np.count_nonzero(diff)),
                max_abs=float(np.max(np.abs(diff),initial=0.)),
                max_reference=float(np.max(np.abs(x),initial=0.)))


def measured(left,right):
    files=[left,right]
    for key in ["nstep_coarse","time","aexp","mass_sph","mass_tot_0","const"]:
        np.testing.assert_array_equal(left["header"].attrs[key],right["header"].attrs[key])
    assert left["header"].attrs["nstep_coarse"].item()==11
    assert left["header"].attrs["epot_tot_int"].item()!=right["header"].attrs["epot_tot_int"].item()
    result={}
    for group in ("amr","hydro","gravity"):
        assert set(left[group])==set(right[group])
    assert "level_14" in left["hydro"]
    for level in left["hydro"]:
        grid=[f["amr"][level] for f in files]
        order=[np.lexsort([g[f"xg_{i}"][:] for i in (3,2,1)]) for g in grid]
        row={}
        for axis in (1,2,3):
            assert compare(grid,f"xg_{axis}",order,1)["changed"]==0
        row["topology"]=compare(grid,"son_flag",order,8)
        for cat,names in (("hydro",[f"uold_{i}" for i in range(1,19)]),
                          ("gravity",["phi","f_1","f_2","f_3"])):
            data=[f[cat][level] for f in files]
            for name in names:
                row[name]=compare(data,name,order,8)
                assert row[name]["count"]==row["topology"]["count"]
        result[level]=row
    p=[f["particles"] for f in files]
    order=[np.argsort(g["identity"][:]) for g in p]
    ids=p[0]["identity"][:][order[0]]
    assert len(ids)==49970817 and np.all(ids[1:]>ids[:-1])
    result["particles"]={k:compare(p,k,order,1) for k in
                         ("identity","mass","levelp","x_1","x_2","x_3","v_1","v_2","v_3")}
    return result


with h5py.File(sys.argv[1]) as a, h5py.File(sys.argv[2]) as b:
    values=measured(a,b)
    changes={f"{name}/{key}": v["changed"] for name, row in values.items()
             for key, v in row.items() if v["changed"]}
    print(json.dumps(dict(changed=changes,fields=values),indent=2,allow_nan=False))
