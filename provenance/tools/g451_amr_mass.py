"""Contrast fixed G451 gas volumes where either original zoom develops a finer mesh."""
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_birth_conditions import fields
from g451_rank_epoch import verify_l32_z39, verify_recovered_q39
from g451_refine import counts
from lcdm_g205_spatial_refinement_z49 import (CHILD_BITS, cell_keys, grid_parent_coordinates,
                                             read_grid_keys, verify_nested_mesh)

SIDE = 4096
BASE = 256
STRIDE = (SIDE // BASE)**3
ZONES = ("outside", "trace_except_inner", "inner")
EPOCHS = ("l4", "q4", "l5", "q5")


def registration(path):
    with gzip.open(path, "rt") as f:
        rows = list(csv.DictReader(f))
    xyz = np.array([[int(row[k]) for k in ("ix", "iy", "iz")] for row in rows])
    core = np.array([int(row["intersection"]) for row in rows])
    if (xyz.shape != (2015, 3) or np.any((xyz < 0) | (xyz >= BASE))
            or len(np.unique(xyz, axis=0)) != 2015 or not np.isin(core, (0, 1)).all()
            or core.sum() != 175):
        raise ValueError("Invalid Group 451 parent selection")
    return dict(zip(cell_keys(xyz, BASE), core+1, strict=True))


def parents(f):
    if "amr/level_13" not in f:
        if np.any(f["amr/level_12/son_flag"][:]):
            raise ValueError("Missing level 13")
        return np.array([], dtype=np.int64)
    keys, _ = read_grid_keys(f, 13)
    verify_nested_mesh(f, 13, keys)
    return keys


def index_for(keys):
    """Include every level-12 site in the same level-eight cells as the selection."""
    xyz = np.column_stack(np.unravel_index(keys, (SIDE,)*3))
    return np.unique(cell_keys(xyz >> 4, BASE))


def restrict(f, model, base_keys, sph, cic=None):
    """Sum disjoint leaves in fixed comoving cells. Never use gas stored in a split parent."""
    n = len(base_keys)*STRIDE
    finder = np.full(BASE**3, -1, dtype=np.int32)
    finder[base_keys] = np.arange(len(base_keys))
    volume = np.zeros(n, dtype=np.int64)
    rho, tracer = np.zeros((2, n))
    dm = np.full(n, np.nan) if cic is not None else None
    present = np.zeros(n, bool)
    split = np.zeros(n, bool)
    slot = {"q":19, "l":18}[model]
    for lev in range(12, 21):
        key = f"level_{lev}"
        if key not in f["amr"]:
            continue
        mesh, hydro = f["amr"][key], f["hydro"][key]
        if lev > 13:
            verify_nested_mesh(f, lev)
        size = len(mesh["xg_1"])
        if (any(len(mesh[f"xg_{i}"]) != size for i in (2, 3))
                or any(t.shape != (8*size,) for t in
                       [mesh["son_flag"], hydro["uold_1"], hydro[f"uold_{slot}"]])):
            raise ValueError("Mesh and gas sizes disagree")
        for j in range(0, size, 65536):
            s = slice(j, min(size, j+65536))
            xyz = np.column_stack([mesh[f"xg_{i}"][s] for i in (1, 2, 3)])
            octs = grid_parent_coordinates(xyz, lev)
            rows = finder[cell_keys(octs >> (lev-9), BASE)]
            keep = np.flatnonzero(rows >= 0)
            if not keep.size:
                continue
            loc = ((octs[keep, None, :]*2+CHILD_BITS) >> (lev-12)).reshape(-1, 3)
            p = STRIDE*rows[keep].astype(np.int64).repeat(8)+cell_keys(loc % 16, 16)
            cell = (8*keep[:, None]+np.arange(8)).ravel()
            section = slice(8*s.start, 8*s.stop)
            flag = mesh["son_flag"][section][cell]
            if not np.isin(flag, (0, 1)).all() or (lev == 20 and flag.any()):
                raise ValueError("Invalid octree flags")
            if lev == 12:
                if present[p].any() or len(np.unique(p)) != len(p):
                    raise ValueError("Duplicate level-12 cell")
                present[p] = True
                split[p] = flag.astype(bool)
                if dm is not None:
                    dm[p] = cic[section][cell]
            leaf = flag == 0
            p = p[leaf]
            d, t = (hydro[f"uold_{k}"][section][cell[leaf]] for k in (1, slot))
            if not np.all(np.isfinite(d) & (d > 0) & (t >= -1e-7*d) & (t <= (1+1e-7)*d)):
                raise ValueError("Invalid gas or tracer")
            weight = 8**(20-lev)
            np.add.at(volume, p, weight)
            np.add.at(rho, p, weight*d)
            np.add.at(tracer, p, weight*t)
    if not np.array_equal(volume, present.astype(np.int64)*8**8):
        raise ValueError("Incomplete leaf coverage in a level-12 volume")
    if dm is not None and not np.all(np.isfinite(dm[present]) & (dm[present] >= 0)):
        raise ValueError("Missing CDM counts")
    tagged = tracer > .5*rho
    rho[~present] = np.nan
    return dict(gas=rho/(8**20*sph), tagged=tagged, split=split, dm=dm)


def snapshot(path, label, base_keys):
    run = path.parents[1]
    model = label[0]
    summary = json.loads((run/"summary.json").read_text())
    cfg = fields(run/"effective.nml")
    if (summary["model"] != model or summary["checkpoint_bytes"] != path.stat().st_size
            or any(summary[k] for k in ("sinks", "active_stars", "cumulative_births"))
            or cfg["ivar_refine"] != ("18" if model == "l" else "0")
            or cfg["m_refine"] != ("100*8.0d0" if model == "l" else "32768.,4096.,512.,64.,9*8.")
            or {"dr_proper", "cic_levelmax"} & cfg.keys()):
        raise ValueError("Not the original G451 gas and refinement settings")
    with h5py.File(path) as f:
        h = f["header"].attrs
        a, om, ob, h0, box, sph = [h[k].item() for k in
                                   ("aexp", "omega_m", "omega_b", "h0", "boxlen_ini", "mass_sph")]
        np.testing.assert_allclose([a, a], [summary["aexp"], .025 if label[1] == "5"
                                    else .020007157295233967], rtol=1.e-11, atol=0)
        np.testing.assert_allclose([om, ob, h0, box, sph*SIDE**3],
                                   [.315 if model == "l" else .0493017, .0493017, 67.36, 25., ob/om],
                                   rtol=1.e-6, atol=0)
        if (h["nstep_coarse"].item() != summary["step"] or h["levelmin"].item() != 8
                or h["nlevelmax"].item() != 20 or (model == "q" and summary["particles"])):
            raise ValueError("Wrong G451 snapshot")
        if label[1] == "4" and parents(f).size:
            raise ValueError("Expected no initial cells with children at the earlier snapshot")
        meta = dict(run=run.name, step=summary["step"], aexp=a, mass_sph_code=sph)
        cic = None
        if label == "l5":
            cut = float(cfg["mass_cut_refine"].replace("d", "e"))
            assert cut == 2.4548692939182124e-11 and float(cfg["var_cut_refine"].replace("d", "e")) == .5
            cic, meta["cic"] = counts(f, cut, (1-ob/om)/SIDE**3)
        return restrict(f, model, base_keys, sph, cic), meta

def growth(rows, select, weights=None):
    """Mass ratios in equal comoving volumes. Use identical support and weights at both times."""
    if not np.any(select):
        return None
    gas = {k: float(np.average(rows[k]["gas"][select], weights=weights)) for k in EPOCHS}
    if not all(np.isfinite(v) and v > 0 for v in gas.values()):
        raise ValueError("Invalid matched density")
    ratios = {m: gas[m+"5"]/gas[m+"4"]-1 for m in "lq"}
    return dict(cells=int(select.sum()), gas_in_initial_mass_units=gas,
                fractional_mass_change=ratios, q_minus_l=ratios["q"]-ratios["l"])


def scores(final, select):
    """Instantaneous level-12 terms reconstructed from the saved gas and particles."""
    gas = final["gas"][select]
    dm = final["dm"][select]
    tag = final["tagged"][select]
    if not gas.size:
        return None
    gas_term = np.where(tag, gas, 0.)
    combined = gas_term+dm
    return dict(cells=gas.size, above_half_tracer=int(tag.sum()),
                peak_gas_term=float(gas_term.max()), peak_cic_count=float(dm.max()),
                peak_total=float(combined.max()), gas_sufficient=int(np.sum(gas_term >= 8)),
                needs_cdm=int(np.sum((gas_term < 8) & (combined >= 8))),
                below_even_with_cdm=int(np.sum(combined < 8)))


def summarize(rows, regions):
    valid = np.logical_and.reduce([np.isfinite(rows[k]["gas"]) for k in EPOCHS])
    l, q = rows["l5"], rows["q5"]
    refined = l["split"] | q["split"]
    if len(regions)*STRIDE != len(refined):
        raise ValueError("Invalid fixed volume list")
    out = {}
    for idx, name in enumerate(ZONES):
        region = np.repeat(regions == idx, STRIDE)
        targets = refined & region
        both = targets & valid
        control = ~refined & region & valid
        # Split stratum weights in proportion to the count of selected sites.
        nt, nc = [mask.reshape(-1, STRIDE).sum(axis=1) for mask in (both, control)]
        paired = both & np.repeat(nc > 0, STRIDE)
        mask = control & np.repeat(nt > 0, STRIDE)
        bins = np.flatnonzero(mask)//STRIDE
        weights = nt[bins]/nc[bins]
        np.testing.assert_allclose(weights.sum(), paired.sum(), atol=1.e-10, rtol=1.e-12)
        out[name] = dict(
            base_parents=int(np.sum(regions == idx)), selected=int(targets.sum()),
            refined_l=int(np.sum(region & l["split"])), refined_q=int(np.sum(region & q["split"])),
            refined_both=int(np.sum(region & l["split"] & q["split"])),
            missing_any=int(np.sum(targets & ~valid)), no_control=int(np.sum(both & ~paired)),
            lcdm_refined_scores=scores(l, region & l["split"]), all_matched=growth(rows, both),
            matched_with_control=growth(rows, paired), unrefined_control=growth(rows, mask, weights))
    return out


def run(root, reference):
    l5 = verify_l32_z39(root/"g451_z39_l_1913267")
    q5 = verify_recovered_q39(root/"g451_z39_q_1910324")
    paths = dict(l4=root/"g451_step621_l_1804836/output_00004/data_00004.h5",
                 q4=root/"g451_step621_q_1804835/output_00004/data_00004.h5", l5=l5, q5=q5)
    selection = registration("parent_cells.csv.gz")
    keys = {}
    for m in "lq":
        path = paths[m+"5"]
        if not (path.parents[1]/"output_00004/data_00004.h5").samefile(paths[m+"4"]):
            raise ValueError("Not a continuous restart")
        with h5py.File(path) as f:
            keys[m] = parents(f)
        ref = reference[m]
        assert path.parents[1].name == ref["writer"] and ref["refined_initial_cells"] == len(keys[m])
    base = index_for(np.union1d(keys["l"], keys["q"]))
    if not len(base):
        return dict(status="no_refined_volumes")
    regions = np.array([selection.get(k, 0) for k in base])
    states, meta = {}, {}
    # The particle interpolation can overlap the other three gas reads.
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks = {k: pool.submit(snapshot, paths[k], k, base) for k in ("l5", "q5", "l4", "q4")}
        for k in EPOCHS:
            states[k], meta[k] = tasks[k].result()
            print(k, meta[k], flush=True)
    for m in "lq":
        np.testing.assert_allclose(meta[m+"4"]["mass_sph_code"], meta[m+"5"]["mass_sph_code"],
                                   rtol=1.e-12, atol=0)
    zones = summarize(states, regions)
    for name, zone in zones.items():
        for m in "lq":
            assert zone["refined_"+m] == reference[m]["totals"][name]["volume_in_base_cells"]*STRIDE
    return dict(status="measured", inputs=meta, zones=zones, comoving_kpc_h=25000/SIDE,
                selection="Union of sites refined in either model at z=39. Fixed Eulerian volumes.",
                scope="Conditional on mesh selection. Counts at output cannot identify the first flag, "
                      "isolate the force law or demonstrate rotational support.")


if __name__ == "__main__":
    assert __debug__
    result = run(Path(sys.argv[1]), json.loads(Path("fine_region.json").read_text()))
    with Path("matched.json").open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        print(file=f)
