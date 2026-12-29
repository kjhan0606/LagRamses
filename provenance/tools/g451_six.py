"""How do the six original trace volumes sample the G451 gas on a common grid?"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.spatial import cKDTree

from g451_box_expansion import census, direct, OFFSETS, selftest
from g451_expansion import N, SHAPE, evolved_grid, read, regions
from g451_gas_peaks import peaks


def traces():
    shift = np.array(read("seed.json")["shift_xyz"])
    masks = {}
    with open("targets.csv") as f:
        for row in csv.DictReader(f):
            if row["engineering_shortlist"] != "True":
                continue
            group = int(row["group"])
            anchor = Path(row["anchor"])
            with np.load(anchor/"candidate_traces.npz", allow_pickle=False) as archive:
                xyz = archive[f"g{group}_r3_cell_xyz"].astype(int)
            assert xyz.shape == (int(row["traced"]), 3)
            np.testing.assert_array_equal((xyz+.5)/N, np.loadtxt(anchor/f"points_g{group}.txt"))
            masks[group] = (xyz+shift) % N
    assert sorted(masks) == [434,451,470,487,503,1059]
    union = np.concatenate(list(masks.values()))
    assert len(np.unique(union, axis=0)) == len(union)
    _, ref = regions()
    assert set(map(tuple, masks[451])) == set(map(tuple, ref["trace"]))
    return masks, union


def translations(selected, union):
    """Count selected cells at each rigid translation of the trace union."""
    mask = np.zeros(selected.shape)
    mask[tuple(union.T)] = 1
    raw = irfftn(rfftn(selected.astype(float))*rfftn(mask).conj(), s=mask.shape)
    counts = np.rint(raw).astype(np.int32)
    assert np.max(abs(raw-counts)) < 1.e-6 and counts.min() >= 0
    assert counts.sum() == int(selected.sum())*len(union)
    for offset in ((0,0,0),(2,1,0),(-5,-1,4)):
        idx = (union+offset) % mask.shape
        assert counts[offset] == selected[tuple(idx.T)].sum()
    value = counts[0,0,0]
    return dict(box=int(selected.sum()), observed=int(value),
                translations=counts.size, less=int((counts<value).sum()),
                equal=int((counts==value).sum()), zero=int((counts==0).sum()),
                mean=float(counts.mean()))


def sample(path, stage, model, masks, union):
    history = read("report.json") if stage=="step621" else read("region_history.json")[stage]
    a,data,dx,hubble = evolved_grid(Path(path),model,read("coverage.json")[stage][model],
                                    history["models"][model])
    rho,rate = census(data,dx,hubble)
    ref = read("census.json")["epochs"][stage][model]
    np.testing.assert_allclose([1/a-1,4*dx,rho.max(),rate.min()],
                               [ref["redshift"],ref["radius_kpc"],ref["density"]["maximum"],
                                ref["D"]["minimum"]],rtol=1.e-11)
    assert np.count_nonzero(rate<0) == ref["contracting"] == 0
    for cells in masks.values():
        xyz = cells[0]
        np.testing.assert_allclose(direct(data,dx,hubble,xyz),
                                   [rho[tuple(xyz)],rate[tuple(xyz)]],rtol=1.e-11)
    del data
    centres, stats = peaks(rho,rate,OFFSETS)
    assert stats["selected"] and not stats["tied"]
    if stage == "extend":
        assert len(centres) == {"l":5556,"q":7}[model]
    selected = np.zeros(SHAPE,dtype=bool)
    selected[tuple(centres.T)] = True
    top = np.array(np.unravel_index(rho.argmax(),SHAPE))
    joint = (rho>1) & (rate<1)
    assert int(joint.sum()) == ref["slower_and_dense"]
    tree = cKDTree(centres,boxsize=N)
    summaries = {}
    for group, cells in masks.items():
        idx = tuple(cells.T)
        distance, which = tree.query(cells)
        closest = centres[which[distance.argmin()]]
        summaries[group] = dict(cells=len(cells), dense_slow=int(joint[idx].sum()),
                                mean_density=float(rho[idx].mean()), mean_D=float(rate[idx].mean()),
                                min_D=float(rate[idx].min()), max_density=float(rho[idx].max()),
                                peaks=int(selected[idx].sum()), closest_peak=closest.tolist(),
                                nearest_cells=float(distance.min()),
                                to_densest_cells=float(cKDTree(cells,boxsize=N).query(top)[0]))
    translations_by_cut = dict(peaks=translations(selected,union), dense_slow=translations(joint,union))
    for p in (10,1):
        high = np.quantile(rho,1.-p/100.)
        low = np.quantile(rate,p/100.)
        both = (rho>=high) & (rate<=low)
        key = f"joint_{p}pct"
        translations_by_cut[key] = dict(rho_min=float(high), D_max=float(low),
                                        **translations(both,union))
        for group, cells in masks.items():
            summaries[group][key] = int(both[tuple(cells.T)].sum())
    return dict(z=1/a-1, radius_kpc=4*dx, densest=top.tolist(), min_D=float(rate.min()),
                catalog=stats, groups=summaries, union=translations_by_cut)


if __name__ == "__main__":
    selftest()
    masks, union = traces()
    report = dict(trace_cells=len(union), shift=read("seed.json")["shift_xyz"], maps={})
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,l,q = line.split()
        for model,path in (("l",l),("q",q)):
            if path != "q_only":
                key = stage+"_"+model
                result = sample(path,stage,model,masks,union)
                print(key,result["catalog"],result["union"]["peaks"],flush=True)
                report["maps"][key] = result
    assert list(report["maps"]) == ["extend_l","extend_q","step621_q"]
    Path("sampling.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
