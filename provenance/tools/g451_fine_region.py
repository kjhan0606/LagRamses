"""Locate G451 gas above the initial mesh in the two original z=39 outputs."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_rank_epoch import verify_l32_z39, verify_recovered_q39
from g451_region_history import registration
from lcdm_g205_spatial_refinement_z49 import (grid_parent_coordinates,
                                             read_grid_keys, verify_nested_mesh)
from ramses_snapshot_units import physical_units

ZONES = ("outside", "trace_except_inner", "inner")
INITIAL, MAXIMUM = 12, 20


def zone_map(cells, inner):
    if (cells.shape != (len(inner), 3) or inner.dtype.kind != "b" or cells.dtype.kind not in "iu"
            or np.any((cells < 0) | (cells >= 256)) or len(np.unique(cells, axis=0)) != len(inner)):
        raise ValueError("Invalid fixed G451 cells")
    zones = np.zeros((256,)*3, dtype=np.uint8)
    zones[tuple(cells.T)] = 1 + inner.astype(np.uint8)
    return zones


def locate(f, slot, zones, mass_unit):
    """Count each leaf once. Disjoint zones refer to fixed positions in the parent box."""
    if slot not in (18,19) or not np.isfinite(mass_unit) or mass_unit <= 0:
        raise ValueError("Unknown tracer or mass scale")
    levels = {}
    expected = len(f["amr/level_12/xg_1"])
    # Every refined parent supplies exactly one oct at the next level.
    n_fine = 0
    for level in range(INITIAL+1, MAXIMUM+1):
        key = f"level_{level}"
        if key not in f["amr"]:
            if key in f["hydro"]:
                raise ValueError("Orphan hydro level")
            if expected and np.any(f[f"amr/level_{level-1}/son_flag"][:]):
                raise ValueError("Missing child octs")
            expected = 0
            continue
        if not expected or key not in f["hydro"]:
            raise ValueError("Disconnected AMR levels")
        keys, centres = read_grid_keys(f,level)
        if not len(keys) or len(keys) != f["amr"][key].attrs["ngrid_total"].item():
            raise ValueError("Incorrect oct count")
        verify_nested_mesh(f,level,keys)
        expected = len(keys)
        if level == INITIAL+1:
            n_fine = len(keys)
        flags = f["amr"][key]["son_flag"][:]
        gas = f["hydro"][key]
        if (flags.shape != (8*len(keys),) or not np.isin(flags,[0,1]).all()
                or (level == MAXIMUM and flags.any())
                or any(gas[f"uold_{k}"].shape != flags.shape for k in (1,slot))):
            raise ValueError("Misaligned leaf data or illegal child")
        # At these levels a whole oct lies within one level-eight cell.
        base = grid_parent_coordinates(centres,level) >> (level-1-8)
        where = zones[tuple(base.T)]
        leaf = np.flatnonzero(flags == 0)
        d, t = (gas[f"uold_{k}"][:][leaf] for k in (1,slot))
        if not np.all(np.isfinite(d) & (d>0) & np.isfinite(t) & (t>=-1e-7*d) & (t<=(1+1e-7)*d)):
            raise ValueError("Invalid fine gas")
        tag = t > .5*d
        zone = where[leaf//8]
        rows = {}
        for i,name in enumerate(ZONES):
            at = zone == i
            rows[name] = dict(leaves=int(at.sum()), tagged_leaves=int((at & tag).sum()),
                              gas_msun=float(d[at].sum(dtype=float)*mass_unit/8**level),
                              tagged_gas_msun=float(d[at & tag].sum(dtype=float)*mass_unit/8**level))
        assert sum(r["leaves"] for r in rows.values()) == len(leaf)
        levels[level] = rows
    totals = {}
    for name in ZONES:
        count = sum(rows[name]["leaves"]*8**(MAXIMUM-lev) for lev,rows in levels.items())
        totals[name] = dict(volume_in_base_cells=count/8**(MAXIMUM-8),
                            **{k:sum(rows[name][k] for rows in levels.values())
                               for k in ("leaves","tagged_leaves","gas_msun","tagged_gas_msun")})
    assert sum(row["volume_in_base_cells"] for row in totals.values()) == n_fine/8**(INITIAL-8)
    mass = sum(r["gas_msun"] for r in totals.values())
    trace = totals["trace_except_inner"]["gas_msun"] + totals["inner"]["gas_msun"]
    return dict(levels=levels, totals=totals, refined_initial_cells=n_fine,
                fraction_of_fine_gas_inside_trace=trace/mass if mass else None,
                fraction_of_fine_gas_inside_inner=totals["inner"]["gas_msun"]/mass if mass else None)


def measure(run, model, zones):
    path = {"l":verify_l32_z39, "q":verify_recovered_q39}[model](run)
    state = json.loads((run/"summary.json").read_text())
    with h5py.File(path,"r") as f:
        h = f["header"].attrs
        a, w, h0, om = (h[k].item() for k in ("aexp","boxlen_ini","h0","omega_m"))
        np.testing.assert_allclose([a,w,h0,om],[.025,25.,67.36,.315 if model=="l" else .0493017],
                                   rtol=1e-6,atol=0)
        units = physical_units(path,a,w,h0,om)
        result = locate(f,18 if model=="l" else 19,zones,units.mass_msun)
        # Starting at level 8, replacing a parent by eight cells adds seven leaves.
        leaves = 8**8 + 7*sum(len(f[f"amr/level_{l}/xg_1"]) for l in range(9,21)
                              if f"level_{l}" in f["amr"])
        assert leaves == state["leaves"]
    return dict(writer=run.name,step=state["step"],aexp=a,initial_level=INITIAL,
                trace_volume_fraction=sum(result["totals"][n]["volume_in_base_cells"]
                                          for n in ZONES[1:])/2015,
                inner_volume_fraction=result["totals"]["inner"]["volume_in_base_cells"]/175,
                **result)


if __name__ == "__main__":
    assert __debug__
    _, cells, masks, _ = registration()
    fixed = zone_map(cells,masks["intersection"])
    reports = {m:measure(Path(run),m,fixed) for m,run in zip("lq",sys.argv[1:],strict=True)}
    np.testing.assert_allclose(reports["l"]["aexp"],reports["q"]["aexp"],rtol=1e-11,atol=0)
    with Path("fine_region.json").open("x") as out:
        json.dump(reports,out,indent=2,allow_nan=False)
        print(file=out)
