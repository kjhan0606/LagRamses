"""Fixed comoving spheres in the calibrated 100 Mpc/h parents at two epochs."""
import csv
import json
from pathlib import Path

import numpy as np
from g434_matched_density import grafic_density, snapshot_density
from ramses_snapshot_units import CRITICAL_DENSITY_H1


def rows(file):
    with open(file) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def stencil(r):
    dx = np.indices([2*r+1]*3).reshape(3, -1).T-r
    return dx[np.sum(dx**2, axis=1) <= r*r]


def average(pair, points, offsets):
    out = []
    for start in range(0, len(points), 128):
        idx = tuple(((points[start:start+128, None, :] + offsets) % 256).transpose(2, 0, 1))
        out.append(np.column_stack([field[idx].mean(axis=1) for field in pair]))
    return np.vstack(out)


def main(epoch=.02000715729523397):
    catalog = rows("catalog.tsv")
    pilot = rows("pilot.tsv")
    assert len(pilot) == 6 and all(r in catalog for r in pilot)
    samples = {}
    for tag, size in (("q",54), ("l",13610), ("random",8192)):
        block = sorted((r for r in catalog if r["sample_signs"].startswith(tag+"_")),
                       key=lambda r: int(r["source_index"]))
        assert [int(r["source_index"]) for r in block] == list(range(size))
        samples[tag] = np.array([[int(r["i"+k]) for k in "xyz"] for r in block])
    assert tuple(samples["l"][11234]) == (210,232,191)
    widths = [2,4,6,8]
    windows = {r: stencil(r) for r in widths}
    assert [len(s) for s in windows.values()] == [33,257,925,2109]
    # The two-cell sphere is the original 33-cell inner region. Larger
    # spheres include its environment outside the high resolution region.
    rates = np.load("values.npz", allow_pickle=False)
    changes, output, summary = {}, [], []
    for model in ("q","l"):
        root = Path(model)
        x, raw = grafic_density(root/"ic8/ic_deltab")
        y, meta = snapshot_density(root/"output_00001/data_00001.h5")
        info = json.loads((root/"summary.json").read_text())
        assert info["saved"] == meta and x.shape == y.shape == (256,)*3
        assert x.min() > -1 and y.min() > -1 and abs(y.mean()) < 1.e-12
        np.testing.assert_allclose(meta["aexp"], epoch, rtol=1.e-10, atol=0)
        np.testing.assert_allclose([meta[k] for k in ("h0","omega_b","omega_m","boxlen_ini")],
                                   [67.36,.0493017,.0493017 if model=="q" else .315,100],rtol=1.e-6)
        np.testing.assert_array_equal(raw["origin_mpc"], [0.,0.,0.])
        np.testing.assert_allclose(raw["cell_mpc"]*256*raw["h0"]/100,100.,rtol=1.e-6)
        mass = CRITICAL_DENSITY_H1*(raw["h0"]/100)**2*raw["omega_b"]*raw["cell_mpc"]**3
        for r, window in windows.items():
            mean_mass = mass*len(window)
            for tag, points in samples.items():
                initial, final = average((x,y), points, window).T
                ref_mass, rate = rates[f"{tag}_{model}_{r}"].T
                np.testing.assert_allclose((1+initial)*mean_mass,ref_mass,rtol=1.e-12,atol=0)
                changes[tag,r,model] = (final-initial, final, rate)
                for site in pilot:
                    if not site["sample_signs"].startswith(tag+"_"):
                        continue
                    j = int(site["source_index"])
                    output.append(dict(site=site["sample_signs"], model=model, radius_cells=r,
                                       radius_mpc_h=r*100/256, count=len(window), initial_delta=initial[j],
                                       final_delta=final[j], mass_z99_msun=ref_mass[j],
                                       mass_end_msun=(1+final[j])*mean_mass,
                                       mass_change_msun=(final[j]-initial[j])*mean_mass,
                                       initial_moving_rate_per_myr=rate[j]))
        del x,y
    for tag in samples:
        for r in widths:
            dq,q,rq = changes[tag,r,"q"]
            dl,l,rl = changes[tag,r,"l"]
            selected = (rq>0)&(rl>0)
            up = (dq>0)&(dl>0)
            dense = (q>0)&(l>0)
            summary.append(dict(sample=tag, radius_cells=r, total=len(q), both_positive_rate=int(selected.sum()),
                                both_increased=int(up.sum()), both_increased_from_positive=int((selected&up).sum()),
                                both_above_mean=int(dense.sum()), positive_increased_overdense=int((selected&up&dense).sum()),
                                correlation_change=np.corrcoef(dq,dl)[0,1], correlation_end=np.corrcoef(q,l)[0,1]))
            for row in output:
                if not row["site"].startswith(tag+"_") or row["radius_cells"] != r:
                    continue
                for ref in (tag, "random"):
                    delta, final, _ = changes[ref,r,row["model"]]
                    row["end_fraction_le_"+("own" if ref==tag else ref)] = np.mean(final<=row["final_delta"])
                    row["change_fraction_le_"+("own" if ref==tag else ref)] = np.mean(
                        delta<=row["final_delta"]-row["initial_delta"])
    assert len(output)==48 and len(summary)==12
    for filename, table in (("apertures.csv",output),("populations.csv",summary)):
        assert all(np.isfinite(v) for row in table for v in row.values() if not isinstance(v, str))
        with open(filename,"x",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(table[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)
    return samples, pilot, changes


if __name__ == "__main__":
    main()
