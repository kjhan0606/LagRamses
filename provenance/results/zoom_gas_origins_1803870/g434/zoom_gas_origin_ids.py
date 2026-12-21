"""Register both baryon fields at the same parent IDs and measure their initial spatial overlap."""
import csv
import gzip
import io
import json
from pathlib import Path
import sys

import numpy as np
from lcdm_g434_trace_density import grid, traced


def register(targets, seed, group):
    with (targets/"targets.csv").open() as stream:
        row, = (r for r in csv.DictReader(stream) if "g"+r["group"] == group and r["engineering_shortlist"] == "True")
    with np.load(targets/row["anchor"]/"candidate_traces.npz") as a:
        ids, cells = a[group+"_r3_ids"], a[group+"_r3_cell_xyz"]
        inner_ids, inner_cells = a[group+"_r2_ids"], a[group+"_r2_cell_xyz"]
    order = np.argsort(ids)
    ids, cells = ids[order], cells[order]
    inner = np.isin(ids, inner_ids)
    assert len(ids) == int(row["traced"]) == len(np.unique(ids)) == len(np.unique(cells, axis=0))
    assert inner.sum() == len(inner_ids) == len(np.unique(inner_ids))
    np.testing.assert_array_equal(cells[np.searchsorted(ids, inner_ids)], inner_cells)
    pts = np.loadtxt(seed/"points.txt")
    np.testing.assert_array_equal((cells+.5)/256, pts[order])
    shift = np.array(json.loads((seed/"regions.json").read_text())[group]["shift"])
    zoom = (cells + shift) % 256
    assert np.all((cells>=0) & (cells<256))
    fields = []
    for branch, omega in (("l", .315), ("q", .0493017)):
        directory = seed/branch/"ics/level_012"
        mask, off = grid(directory/"ic_refmap", 99, omega_m=omega)
        density, other = grid(directory/"ic_deltab", 99, omega_m=omega)
        np.testing.assert_array_equal(off, other)
        field = traced(mask, density, off, zoom)
        field += 1
        np.maximum(field, .1, out=field)
        # Fraction of the cosmological baryon mass of the box, common unit across the two backgrounds.
        field /= 8.**12
        fields.append(field)
    masses = [f.sum(axis=1) for f in fields]
    totals = [v.sum() for v in masses]
    weights = [v/t for v,t in zip(masses,totals,strict=True)]
    common = np.empty(len(ids))
    for i in range(len(ids)):
        common[i] = np.minimum(fields[0][i]/totals[0], fields[1][i]/totals[1]).sum()
    parent_overlap = np.minimum(*weights).sum()
    assert 0 < common.sum() <= parent_overlap + 1.e-13 <= 1 + 1.e-12
    np.testing.assert_allclose(parent_overlap, 1 - .5*np.abs(weights[0]-weights[1]).sum(), atol=1.e-14, rtol=0)
    with gzip.GzipFile("origins.csv.gz", "wb", mtime=0) as gz, io.TextIOWrapper(gz, newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["parent_dm_id","ix","iy","iz","zoom_ix","zoom_iy","zoom_iz","in_r2_selection",
                         "lcdm_mass_over_box_baryons","qumond_mass_over_box_baryons","common_fine_weight"])
        for j, key in enumerate(ids):
            writer.writerow([key,*cells[j],*zoom[j],int(inner[j]),masses[0][j],masses[1][j],common[j]])
    with gzip.open("origins.csv.gz", "rt") as stream:
        saved = list(csv.DictReader(stream))
    np.testing.assert_array_equal([int(r["parent_dm_id"]) for r in saved], ids)
    for model, mass in zip(("lcdm","qumond"), masses, strict=True):
        np.testing.assert_array_equal([float(r[model+"_mass_over_box_baryons"]) for r in saved], mass)
    return dict(group=group, seed=str(seed), shift_xyz=shift.tolist(), epoch_redshift=99,
                r3_cells=len(ids), r2_cells=int(inner.sum()), full_trace_box_baryon_fractions=totals,
                r2_fraction_of_r3_gas=[float(w[inner].sum()) for w in weights],
                common_normalized_weight_level8=float(parent_overlap), common_normalized_weight_level12=float(common.sum()))


if __name__ == "__main__":
    targets, seed, group = sys.argv[1:]
    print(json.dumps(register(Path(targets),Path(seed), group), indent=2, allow_nan=False))
