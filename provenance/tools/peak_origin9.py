"""Measure the mass from a common initial volume, with no clipping of tracer errors."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
import re


def inventory(path):
    log = Path(path).read_text()
    assert "Run completed" in log and "nvar= 18" in log
    parts = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+", log)
    rows = np.array([list(map(float, block.split()[:33])) for block in parts[2::2]])
    assert rows.shape[1] == 33 and np.isfinite(rows).all() and (rows[:,2]==18).all()
    return parts[1::2], rows

N = 256
branch, = sys.argv[1:]
receipt = json.loads(Path("origin.json").read_text())
assert receipt["branch"] == branch
initial = receipt["predicted_mass"]
ref = json.loads(Path("reference/summary.json").read_text())
summary = json.loads(Path("epoch.json").read_text())
assert ref["steps"] == summary["steps"]
for result in (ref, summary):
    assert result["leaves"] == N**3
    np.testing.assert_allclose(result["aexp"], .10003091600664463, rtol=1e-10)
phases, now = inventory("rank_0.log")
stages, before = inventory("reference/rank_0.log")
assert phases == stages and len(phases) == 4*summary["steps"]
assert np.all(before[:,20] == 0) and np.all(now[:,24] == 0)
np.testing.assert_allclose(now[:,20], initial, rtol=3e-6)
np.testing.assert_allclose(now[:,20], now[0,20], rtol=1e-9)
np.testing.assert_allclose(now[:,1], before[:,1], rtol=1e-10)
np.testing.assert_allclose(now[:,3], before[:,3], rtol=1e-9)
energy_shift = np.max(abs(now[:,7]/before[:,7]-1))


def read(path, tag):
    with h5py.File(path/"output_00001/data_00001.h5") as f:
        np.testing.assert_allclose(f["header"].attrs["aexp"], ref["aexp"], rtol=1e-10)
        amr = f["amr/level_8"]
        gas = f["hydro/level_8"]
        assert amr["son_flag"].shape == (N**3,) and not amr["son_flag"][:].any()
        xyz = np.column_stack([amr[f"xg_{axis}"][:] for axis in (1,2,3)])
        octs = grid_parent_coordinates(xyz,8)
        keys = np.ravel_multi_index(octs.T, (N//2,)*3)
        assert np.all(np.bincount(keys, minlength=(N//2)**3) == 1)
        data = np.empty((6,N,N,N))
        for j in range(0, len(keys), 65536):
            cells = (2*octs[j:j+65536,None,:]+CHILD_BITS).reshape(-1,3)
            for i,k in enumerate((1,2,3,4,5,18)):
                data[i][tuple(cells.T)] = gas[f"uold_{k}"][8*j:8*j+len(cells)]
        assert np.isfinite(data).all() and data[0].min()>0
        if not tag:
            assert not data[5].any()
        assert np.all(data[4] > .5*np.sum(data[1:4]**2,axis=0)/data[0])
        return data


fields = read(Path("."), True)
baseline = read(Path("reference"), False)
rho, tag = fields[0], fields[5]
np.testing.assert_allclose(tag.mean(), initial, rtol=3e-6)
np.testing.assert_allclose(tag.mean(), now[-1,20], rtol=1e-9)
delta = []
for j in range(5):
    x = baseline[j]
    delta.append(np.linalg.norm(fields[j]-x)/np.linalg.norm(x-x.mean()))
ratio = tag/rho
excess = np.sum(np.maximum(tag-rho,0))/tag.sum()
negative = np.sum(np.maximum(-tag,0))/tag.sum()
result = dict(branch=branch, steps=summary["steps"], a=summary["aexp"],
              initial_mass=initial, final_mass=tag.mean(), max_mass_drift=np.max(abs(now[:,20]/now[0,20]-1)),
              energy_shift=energy_shift, relative_field_shifts=delta, min_fraction=ratio.min(),
              max_fraction=ratio.max(), excess_mass_ratio=excess, negative_mass_ratio=negative,
              affected_cells=int(((ratio < -1e-8) | (ratio > 1+1e-8)).sum()), sites=[])
supply = json.loads(Path("supply.json").read_text())
for site in supply["centres"]:
    radii = []
    for radius in (0,2,4,12):
        offset = np.indices((2*radius+1,)*3).reshape(3,-1).T-radius
        xyz = (np.array(site["xyz"])+offset[(offset**2).sum(axis=1)<=radius**2]) % N
        key = tuple(xyz.T)
        gas, marked = rho[key], tag[key]
        radii.append(dict(radius_cells=radius, cells=len(gas), gas_mass=gas.sum()/N**3,
                          origin_fraction=marked.sum()/gas.sum(), captured_fraction=marked.sum()/tag.sum(),
                          outside_bounds_mass=np.sum(np.maximum(-marked,0)+np.maximum(marked-gas,0))/gas.sum()))
    result["sites"].append(dict(rank=site["rank"], xyz=site["xyz"], radii=radii))
print(json.dumps(result, indent=2, allow_nan=False), flush=True)
assert max(delta) < 1e-4 and energy_shift < 1e-4
assert negative+excess < 1e-4
