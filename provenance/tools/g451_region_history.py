"""Measure gas in the fixed comoving cells selected from the G451 parent.

Do not equate a density maximum in the padded refinement mask with G451.
Cell membership here describes positions, not material carried with the flow.
"""
import csv
import gzip
import json
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import physical_units
from zoom_inner_spin import selections
from zoom_paired_ages import elapsed_myr, read_info


def registration():
    with gzip.open("origins.csv.gz", "rt") as stream:
        rows = list(csv.DictReader(stream))
    ids = np.array([int(r["parent_dm_id"]) for r in rows])
    cells = np.array([[int(r["zoom_i"+d]) for d in "xyz"] for r in rows])
    if len(ids) != 2015 or not np.all(np.diff(ids) > 0) or len(np.unique(cells, axis=0)) != len(ids):
        raise ValueError("Expected 2015 independent registration entries")
    if not np.all((cells >= 0) & (cells < 256)):
        raise ValueError("Invalid base cell")
    masks = selections(451, ids)
    assert masks["intersection"].sum() == 175 and masks["union"].sum() == 223
    # Each parent occupies 1/256^3 of the box. The stored masses are
    # fractions of the homogeneous baryonic mass of the entire box.
    start = {m: np.array([float(r[label+"_mass_over_box_baryons"]) for r in rows])*256**3
             for m, label in (("l", "lcdm"), ("q", "qumond"))}
    return ids, cells, masks, start


def separation_kpc(x, y, box):
    diff = np.asarray(x) - np.asarray(y)
    return np.linalg.norm(diff - np.rint(diff), axis=-1)*box


def stats(mass, initial, last):
    """Integrate over equal-volume base cells. Use no independence assumption."""
    if not (mass.shape == initial.shape == last.shape and np.all(mass > 0)):
        raise ValueError("Invalid matched selection")
    return dict(cells=mass.size, density_over_mean=float(mass.mean()),
                rms_about_region_mean=float(mass.std()), max_density_over_mean=float(mass.max()),
                change_since_z99=float(mass.sum()/initial.sum()-1),
                change_since_last=float(mass.sum()/last.sum()-1),
                gaining_since_last=int(np.sum(mass > last)),
                min_local_change_since_last=float(np.min(mass/last-1)),
                max_local_change_since_last=float(np.max(mass/last-1)))


def measure(path, model, ids, masks, lookup, *, coverage_ic_level=None):
    number = path.stem[-5:]
    run = path.parents[1]
    info = path.with_name(f"info_{number}.txt")
    meta = read_info(info)
    summary = json.loads((run/"summary.json").read_text())
    if summary["model"] != model or int(meta["nstep_coarse"]) != summary["step"]:
        raise ValueError("Unexpected model or time step")
    unit_d, = [float(line.split("=")[1].replace("D", "E")) for line in info.read_text().splitlines()
               if line.partition("=")[0].strip() == "unit_d"]
    slot = {"l": 18, "q": 19}[model]
    mass, marker, volume = np.zeros((3, len(ids)))
    peaks = {}
    nlevel = {}
    leaves = tagged = 0
    coverage = None
    with h5py.File(path) as f:
        hdr = f["header"].attrs
        a, h0, om, ob, width = [np.asarray(hdr[k]).item() for k in
                               ("aexp", "h0", "omega_m", "omega_b", "boxlen_ini")]
        np.testing.assert_allclose([a, a, om, h0], [summary["aexp"], meta["aexp"],
                                   meta["omega_m"], meta["H0"]], rtol=1e-12, atol=0)
        np.testing.assert_allclose([width, om, ob], [25., .315 if model == "l" else .0493017,
                                                    .0493017], rtol=1e-6, atol=0)
        if (hdr["nstep_coarse"].item() != summary["step"] or hdr["levelmin"].item() != 8
                or hdr["boxlen"].item() != 1 or hdr["nboundary"].item() != 0):
            raise ValueError("Invalid checkpoint header")
        if model == "q":
            assert hdr["qumond_force_enabled"].item() == 1
            assert hdr["qumond_source_generation"].item() == summary["step"]
        box = physical_units(path, a, width, h0, om).box_kpc
        if coverage_ic_level is not None:
            from g451_sf_coverage import BirthCoverage

            coverage = BirthCoverage(path, model, hdr, coverage_ic_level)
        for lev in range(8, int(hdr["nlevelmax"].item())+1):
            key = f"level_{lev}"
            if key not in f["amr"]:
                continue
            mesh, gas = f["amr"][key], f["hydro"][key]
            for start in range(0, len(mesh["xg_1"]), 32768):
                octs = slice(start, start+32768)
                sl = slice(8*start, 8*(start+32768))
                flags = mesh["son_flag"][sl]
                if not np.all((flags == 0) | (flags == 1)):
                    raise ValueError("Invalid AMR flags")
                idx = np.flatnonzero(flags == 0)
                if not idx.size:
                    continue
                leaves += idx.size
                parent = grid_parent_coordinates(np.column_stack(
                    [mesh[f"xg_{i}"][octs] for i in (1,2,3)]), lev)
                pos = 2*parent[idx//8]+CHILD_BITS[idx%8]
                base = pos >> (lev-8)
                keyid = lookup[tuple(base.T)]
                region = keyid >= 0
                inside = keyid[region]
                dens, tag, hydrogen = (gas[f"uold_{i}"][sl][idx] for i in (1,slot,7))
                fraction = tag / dens
                if not np.all((dens > 0) & (fraction >= -1.e-7) & (fraction <= 1.+1.e-7)
                              & (hydrogen >= 0) & (hydrogen <= dens*(1.+1.e-7))):
                    raise ValueError("Invalid density or tracer")
                weight = 8.**(8-lev)
                volume += weight*np.bincount(inside, minlength=ids.size)
                mass += weight*np.bincount(inside, weights=dens[region], minlength=ids.size)
                marker += weight*np.bincount(inside, weights=tag[region], minlength=ids.size)
                hit = tag > .5*dens
                tagged += int(hit.sum())
                nlevel[lev] = nlevel.get(lev, 0)+int(hit.sum())
                if coverage is not None:
                    coverage.add(lev, pos, region, dens, fraction, gas, sl, idx)
                inner = np.zeros(len(idx), dtype=bool)
                inner[region] = masks["intersection"][inside]
                for name, cut in (("tag", hit), ("full", region), ("intersection", inner)):
                    loc = np.flatnonzero(cut)
                    if not loc.size:
                        continue
                    j = loc[hydrogen[loc].argmax()]
                    value = float(hydrogen[j]*unit_d/1.66e-24)
                    if name not in peaks or value > peaks[name]["nH_cm3"]:
                        k = keyid[j]
                        peaks[name] = dict(nH_cm3=value, level=lev, width_kpc=box/(2**lev),
                            xyz_box=((pos[j]+.5)/2**lev).tolist(), base_xyz=base[j].tolist(),
                            parent_id=int(ids[k]) if k >= 0 else None,
                            inner=bool(inner[j]), tracer=float(tag[j]/dens[j]))
    np.testing.assert_array_equal(volume, np.ones(ids.size))
    np.testing.assert_allclose(peaks["tag"]["nH_cm3"], summary["peak_tagged_hydrogen_cm3"], rtol=1.e-12)
    assert leaves == summary["leaves"] and tagged == summary["tagged_leaves"]
    age = elapsed_myr(a, h0, om, meta["omega_l"], meta["omega_k"])
    row = dict(step=summary["step"], aexp=a, box_kpc=box,
        Myr_since_z99=age, active_stars=summary["active_stars"], births=summary["cumulative_births"],
        peaks=peaks, tagged_leaves_by_level=nlevel,
        tag_to_full_kpc=float(separation_kpc(peaks["tag"]["xyz_box"], peaks["full"]["xyz_box"], box)),
        tag_to_inner_kpc=float(separation_kpc(peaks["tag"]["xyz_box"], peaks["intersection"]["xyz_box"], box)))
    if coverage is not None:
        row["birth_coverage"] = coverage.report(summary, ids.size)
        row["gas_refinement"] = coverage.refinement()
    return mass/(ob/om), marker/(ob/om), row


def verify_prior(stage, model, cells, initial, mass, tag):
    ref = np.genfromtxt(f"{stage}_cells.csv", names=True, delimiter=",")
    xyz = np.column_stack([ref[k] for k in ("ix", "iy", "iz")]).astype(int)
    keys = {tuple(p):i for i,p in enumerate(xyz)}
    assert len(ref) == len(keys) == len(cells)
    order = [keys[tuple(p)] for p in cells]
    for suffix, expected in (("initial",initial), ("final",mass), ("final_tagged",tag)):
        np.testing.assert_allclose(ref[f"{model}_{suffix}"][order], expected, rtol=1.e-12, atol=1.e-14)


def main():
    ids, cells, masks, initial = registration()
    lookup = np.full((256,)*3, -1, dtype=np.int32)
    lookup[tuple(cells.T)] = np.arange(ids.size)
    table = {"parent_id": ids, **{d:v for d,v in zip(("ix","iy","iz"), cells.T)},
             "intersection": masks["intersection"].astype(int), "union": masks["union"].astype(int)}
    table.update({f"{m}_initial": v for m,v in initial.items()})
    previous = initial.copy()
    last_epoch = .01
    result = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage, lpath, qpath = line.split()
        values, models = {}, {}
        for m, path in (("l", lpath), ("q", qpath)):
            mass, tag, row = measure(Path(path), m, ids, masks, lookup)
            if stage in ("epoch", "resume"):
                verify_prior(stage, m, cells, initial[m], mass, tag)
            row["regions"] = {}
            for name, select in masks.items():
                summary = stats(mass[select], initial[m][select], previous[m][select])
                summary["fraction_tagged"] = float(tag[select].sum()/mass[select].sum())
                row["regions"][name] = summary
            table[f"{m}_{stage}"] = mass
            values[m], models[m] = mass, row
            print(stage, m, "verified", flush=True)
        l, q = models["l"], models["q"]
        np.testing.assert_allclose([l["aexp"], l["box_kpc"]], [q["aexp"],q["box_kpc"]], rtol=1.e-10)
        assert last_epoch < q["aexp"] and stage not in result
        distances = {k:float(separation_kpc(l["peaks"][k]["xyz_box"], q["peaks"][k]["xyz_box"],
                                           l["box_kpc"])) for k in l["peaks"]}
        result[stage] = dict(redshift=1/q["aexp"]-1, previous_aexp=last_epoch, models=models,
                             peak_separation_kpc=distances)
        previous, last_epoch = values, q["aexp"]
    assert result
    with open("region_history.json", "x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    with open("parent_cells.csv", "x", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(table)
        writer.writerows(zip(*table.values(), strict=True))


if __name__ == "__main__":
    main()
