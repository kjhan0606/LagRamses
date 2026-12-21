"""Cumulative initial radii and finite-sector bounds in a fixed final gas aperture."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import cell_keys, grid_parent_coordinates

CENTER = np.array([15,226,88])
OFF = np.indices((25,)*3).reshape(3,-1).T-12
OFF = OFF[(OFF**2).sum(axis=1)<=144]
R2 = (OFF**2).sum(axis=1)
XYZ = (OFF+CENTER)%256


def read(root, radius, sector=None):
    meta, origin = [json.loads((root/(k+".json")).read_text()) for k in ("summary","origin")]
    assert origin["centre"]==CENTER.tolist() and origin["radius"]==radius
    assert origin.get("sector")==sector and meta["branch"]=="q" and meta["steps"]==1448
    np.testing.assert_allclose(meta["a"],.10003091600664463,rtol=1e-10)
    assert meta["max_mass_drift"]<1e-8 and meta["negative_mass_ratio"]+meta["excess_mass_ratio"]<1e-6
    with h5py.File(root/"output_00001/data_00001.h5") as f:
        g = f["amr/level_8"]
        coords = np.column_stack([g[f"xg_{i}"][:] for i in (1,2,3)])
        keys = cell_keys(grid_parent_coordinates(coords,8),128)
        assert len(keys)==128**3 and np.all(np.bincount(keys,minlength=128**3)==1)
        assert not g["son_flag"][:].any()
        np.testing.assert_allclose(f["header"].attrs["aexp"],meta["a"],rtol=1e-10)
        lookup = np.empty(len(keys),dtype=int)
        lookup[keys] = np.arange(len(keys))
        index = 8*lookup[cell_keys(XYZ//2,128)] + (XYZ%2)@np.array([1,2,4])
        gas, tag = [f[f"hydro/level_8/uold_{i}"][:][index] for i in (1,18)]
    assert np.isfinite(tag).all() and np.isfinite(gas).all() and np.all(gas>0)
    site, = [s for s in meta["sites"] if s["rank"]==2]
    assert site["xyz"]==CENTER.tolist()
    for a in site["radii"]:
        use = R2<=a["radius_cells"]**2
        assert use.sum()==a["cells"]
        np.testing.assert_allclose([gas[use].sum()/256**3,tag[use].sum()/gas[use].sum()],
                                   [a["gas_mass"],a["origin_fraction"]],rtol=1e-10,atol=1e-14)
    return gas,tag/gas


def bounds(inside, outer, cone, tolerance):
    # Inside is a subset of outer. The exterior cone is disjoint from inside.
    # Target: inside plus the part of the exterior cone inside outer.
    low = np.maximum(0.,np.array([inside,outer,cone])-tolerance)
    high = np.minimum(1.,np.array([inside,outer,cone])+tolerance)
    ok = np.all(low<=high,axis=0) & (low[0]<=high[1]) & (low[0]+low[2]<=1.)
    lower = low[0]+np.maximum(0.,low[1]+low[2]-1.)
    upper = np.minimum(high[1],high[0]+high[2])
    ok &= lower<=upper
    return np.where(ok,lower,0.), np.where(ok,upper,1.), ~ok


def main(mode):
    g,a = read(Path("r12"),12)
    if mode=="baseline":
        h,b = g,a
    else:
        h,b = read(Path("r24"),24)
    if mode=="joint":
        z,c = read(Path("minus_z"),12,"-z")
    out = {}
    for r in (0,2,4,12):
        use = R2<=r*r
        w = g[use]/g[use].sum()
        def mean(x):
            return float(w@x[use])
        d = b-a
        p12,p24 = mean(a),mean(b)
        row = dict(cells=int(use.sum()), fraction_r12=p12, fraction_r24=p24,
                   shell_12_to_24=mean(d), exterior_r24=1-p24,
                   reversed_nesting_mass=mean(np.maximum(-d,0.)),
                   relative_gas_L1=float(np.sum(abs(g[use]-h[use]))/g[use].sum()))
        if mode=="baseline":
            assert p24==p12 and row["reversed_nesting_mass"]==0
            row = dict(cells=row["cells"], fraction_r12=p12, missing_for_90pct=max(0.,.9-p12))
        else:
            row["fraction_r24_own_gas"] = float(h[use]@b[use]/h[use].sum())
        if mode=="joint":
            row["sector_gas_relative_L1"]=float(np.sum(abs(g[use]-z[use]))/g[use].sum())
            row["directional_bounds"]={}
            for eps in (0.,1e-4,1e-3):
                low,high,invalid = bounds(a,b,c,eps)
                row["directional_bounds"][str(eps)] = dict(lower=mean(low),upper=mean(high),
                                                            incompatible_mass=mean(invalid))
        out[r]=row
    return out


if __name__=="__main__":
    mode, = sys.argv[1:]
    assert mode in ("baseline","radial","joint")
    # Exact limiting cases, a nontrivial interval, and an inconsistent pair.
    p = np.array([.5,.5,.5,.6])
    lo,hi,bad = bounds(p,np.array([.5,1.,.8,.5]),np.array([.25,.25,.25,.45]),0.)
    np.testing.assert_allclose(lo,[.5,.75,.55,0.])
    np.testing.assert_allclose(hi,[.5,.75,.75,1.])
    np.testing.assert_array_equal(bad,[False,False,False,True])
    print(json.dumps(main(mode),indent=2,allow_nan=False))
