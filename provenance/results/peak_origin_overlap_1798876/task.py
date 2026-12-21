"""Eulerian overlap of gas carrying the same initial volume label."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.io import FortranFile
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates

N = 256
centre = np.array([15, 226, 88])


def measure(a, b):
    # No clipping. Negative mass makes the overlap interpretation invalid.
    assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    assert a.min() >= 0 and b.min() >= 0 and a.sum() > 0 and b.sum() > 0
    a, b = a/a.sum(), b/b.sum()
    overlap = np.minimum(a,b).sum()
    np.testing.assert_allclose(overlap, 1-np.abs(a-b).sum()/2, atol=1e-12)
    return float(overlap)


def profile(t):
    dx = (np.arange(N)[:,None]-centre+N//2)%N-N//2
    norm2 = dx[:,0,None,None]**2+dx[None,:,1,None]**2+dx[None,None,:,2]**2
    shell = np.bincount(norm2.ravel(), weights=t.ravel())
    cdf = np.cumsum(shell)/shell.sum()
    assert np.all(np.diff(cdf)>=0)
    return dict(rms_cells=np.sqrt(np.arange(len(shell))@shell/shell.sum()),
                capture={str(r):cdf[r*r] for r in (0,2,4,8,12,16,24)},
                enclosing_cells={str(x):float(np.sqrt(np.searchsorted(cdf,x))) for x in (.5,.9,.99)})


def compare(a,b):
    result = dict(q=profile(a), l=profile(b), overlap={})
    last = 0.
    for width in (1,2,4,8,16):
        value = measure(a,b)
        assert value >= last-1e-12
        last = value
        result["overlap"][str(width)] = value
        a,b = (x.reshape((len(x)//2,2)*3).sum(axis=(1,3,5)) for x in (a,b))
    return result


def start(root):
    def load(name):
        with FortranFile(root/"ic8"/name,"r") as f:
            hdr = f.read_record(np.uint8)
            return hdr, np.stack([f.read_reals("<f4").reshape(N,N) for _ in range(N)]).T
    header, rho = load("ic_deltab")
    h, tag = load("ic_pvar_00013")
    np.testing.assert_array_equal(header,h)
    i = np.argwhere(tag)
    assert len(i) == 7153 and np.all(tag[tuple(i.T)]==1)
    assert np.all((((i-centre+128)%256-128)**2).sum(1) <= 144)
    mass = (1.+rho.astype(float))*tag
    return mass


def end(root):
    meta = json.loads((root/"summary.json").read_text())
    with h5py.File(root/"output_00001/data_00001.h5") as f:
        np.testing.assert_allclose(f["header"].attrs["aexp"], .10003091600664463, rtol=1e-10)
        grid = f["amr/level_8"]
        xyz = np.column_stack([grid[f"xg_{axis}"][:] for axis in (1,2,3)])
        octs = grid_parent_coordinates(xyz,8)
        assert len(octs) == (N//2)**3 and not grid["son_flag"][:].any()
        result = np.full((N,N,N), np.nan)
        for j in range(0,len(octs),65536):
            cells = (
                2*octs[j:j+65536,None,:]+CHILD_BITS).reshape(-1,3)
            result[tuple(cells.T)] = f["hydro/level_8/uold_18"][8*j:8*j+len(cells)]
        np.testing.assert_allclose(result.mean(),meta["final_mass"],rtol=1e-10)
    rank2, = [row for row in meta["sites"] if row["rank"]==2]
    cap = profile(result)["capture"]
    for item in rank2["radii"]:
        np.testing.assert_allclose(cap[str(item["radius_cells"])],item["captured_fraction"],atol=1e-12)
    return result


x = np.eye(2)
assert measure(x,x)==1 and measure(x,1-x)==0 and measure(x,np.ones_like(x))==.5
mode, = sys.argv[1:]
assert mode in ("initial","final")
result = {"initial":compare(start(Path("q")), start(Path("l")))}
if mode=="final":
    assert result["initial"] == json.loads(Path("initial.json").read_text())["initial"]
    result["final"] = compare(end(Path("q")), end(Path("l")))
print(json.dumps(result, indent=2, allow_nan=False))
