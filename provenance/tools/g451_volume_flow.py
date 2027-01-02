"""Compare the proper gas expansion rate at the same G451 sites in both runs."""
import gzip
import json
from pathlib import Path
import sys

from numba import njit
import numpy as np
from scipy import ndimage

from g451_gas_wells import N, crop, lattice
from g451_local_gas import expansion
from g451_well_history import domain, load


def offsets():
    xyz, d2, _ = lattice(4)
    inside = d2 <= 16
    ordered = xyz[inside][np.argsort(d2[inside], kind="stable")].astype(np.int64)
    if len(ordered) != 257 or np.count_nonzero(d2 <= 4) != 33:
        raise ValueError("wrong sphere")
    return ordered


@njit(boundscheck=True)
def rates(gas, sites, points, units):
    """Accumulate both spheres once, with the same origin as the peak calculation."""
    out = np.empty((len(sites), 2))
    for n in range(len(sites)):
        a, b, c = sites[n]
        mass = mx = my = mz = px = py = pz = radial = moment = 0.
        for t in range(257):
            x, y, z = points[t]
            i, j, k = a+x, b+y, c+z
            m = gas[i,j,k,0]
            u, v, w = gas[i,j,k,1], gas[i,j,k,2], gas[i,j,k,3]
            if m <= 0:
                raise ValueError("missing leaf")
            mass += m
            mx += m*x
            my += m*y
            mz += m*z
            px += u
            py += v
            pz += w
            radial += x*u + y*v + z*w
            moment += m*(x*x+y*y+z*z)
            if t == 32 or t == 256:
                # r is in cells, p in code units. Supply H r only after removing
                # bulk peculiar motion, including in an asymmetric aperture.
                peculiar = radial - (mx*px + my*py + mz*pz)/mass
                out[n, int(t == 256)] = 1. + units*peculiar/moment
    return out


def evaluate(fields, trace, meta, check_sites):
    if fields.shape[:3] != trace.shape or fields.shape[3] != 11:
        raise ValueError("mismatched field")
    # Keep precisely the original 11^3 coverage rule, without using density.
    good = trace & ndimage.minimum_filter(fields[..., 10] == 1, size=11, mode="constant", cval=0)
    eligible = good[trace]
    sites = np.argwhere(good).astype(np.int32)
    if not len(sites):
        raise ValueError("no full spheres")
    scale = meta["velocity_unit_kms"]
    dx = meta["box_kpc"]/N
    hubble = meta["H_kms_kpc"]
    if min(dx, hubble, scale) <= 0 or not np.isfinite([dx, hubble, scale]).all():
        raise ValueError("invalid units")
    v = rates(np.ascontiguousarray(fields[..., :4]), sites, offsets(), scale/(hubble*dx))
    if not np.isfinite(v).all():
        raise ValueError("nonfinite rate")
    d = np.full((int(trace.sum()), 2), np.nan)
    d[eligible] = v
    # Cross-check the independent aperture implementation in both models at
    # every common peak, at the extrema and along a systematic spatial sample.
    selected = np.unique(np.r_[np.arange(0, len(v), 65536), v.argmin(axis=0), v.argmax(axis=0)])
    audit = {tuple(site) for site in sites[selected]}
    audit.update(check_sites)
    lookup = np.full(trace.shape, -1, dtype=np.int32)
    lookup[good] = np.arange(len(v), dtype=np.int32)
    error = 0.
    for site in audit:
        if any(i < 0 or i >= sz for i, sz in zip(site, trace.shape)) or lookup[site] < 0:
            raise ValueError("peak outside common support")
        expected = expansion(fields[crop(site, 4)], dx, hubble, scale)
        error = max(error, float(np.max(np.abs(v[lookup[site]] - expected))))
    if error > 1.e-9:
        raise ValueError("rate differs from direct measurement")
    return eligible, d, dict(checks=len(audit), max_abs_difference=error)


def summary(v):
    if v.shape != (len(v), 2) or not np.isfinite(v).all():
        raise ValueError("wrong rates")
    return dict(centres=len(v),
                contracting=[int(n) for n in (v < 0).sum(axis=0)],
                contracting_both=int((v.max(axis=1) < 0).sum()),
                slower_than_H_both=int((v.max(axis=1) < 1).sum()),
                faster_than_H_both=int((v.min(axis=1) > 1).sum()),
                minimum=v.min(axis=0).tolist() if len(v) else None,
                median=np.median(v, axis=0).tolist() if len(v) else None,
                maximum=v.max(axis=0).tolist() if len(v) else None)


def paired(rates_l, rates_q):
    if len(rates_l) != len(rates_q):
        raise ValueError("unpaired rates")
    return dict(l=summary(rates_l), q=summary(rates_q),
                l_slower_q_faster_both=int(((rates_l.max(axis=1) < 1) & (rates_q.min(axis=1) > 1)).sum()),
                q_slower_l_faster_both=int(((rates_q.max(axis=1) < 1) & (rates_l.min(axis=1) > 1)).sum()))


def main(epoch):
    ref = json.loads(Path("report.json").read_text())
    if epoch != ref["redshift"] or epoch not in (39, 29) or ref["radii_cells"] != [2, 4]:
        raise ValueError("wrong reference")
    cells = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    if len(cells) != 2015:
        raise ValueError("incomplete registration")
    origin, trace = domain(np.column_stack([cells[key] for key in ("ix", "iy", "iz")]).astype(int))
    if int(trace.sum()) != ref["traced"]:
        raise ValueError("wrong footprint")
    with gzip.open("peaks.json.gz", "rt") as f:
        peaks = {m:[row for row in rows if row["common"]] for m,rows in json.load(f).items()}
    position = {m:[tuple(np.asarray(row["xyz"])-origin) for row in peaks[m]] for m in "lq"}
    wanted = set(position["l"] + position["q"])
    output = dict(epoch=epoch, radii_cells=[2, 4], checks={}, units={}, at_peaks={})
    values, masks = {}, {}
    for line in Path("snapshots.txt").read_text().splitlines():
        model, name = line.split()
        if model in values or model not in ("l", "q"):
            raise ValueError("unexpected model")
        fields, meta = load(Path(name), model, origin, trace.shape)
        saved = ref["models"][model]
        if json.loads(json.dumps(meta)) != saved["meta"]:
            raise ValueError("source changed since the peak comparison")
        output["units"][model] = {k:meta[k] for k in ("aexp", "H_kms_kpc", "box_kpc", "Myr_since_z99")}
        masks[model], values[model], output["checks"][model] = evaluate(fields, trace, meta, wanted)
        del fields
        if int(masks[model].sum()) != saved["baseline"]["searchable_cells"]:
            raise ValueError("different spatial coverage")
        print(model, output["checks"][model], flush=True)
    common = masks["l"] & masks["q"]
    if int(common.sum()) != ref["common"] or not common.any():
        raise ValueError("different common region")
    output["all_sites"] = paired(values["l"][common], values["q"][common])
    index = np.full(trace.shape, -1, dtype=np.int32)
    index[trace] = np.arange(common.size, dtype=np.int32)
    sample = {}
    for source in "lq":
        sites = np.array([index[p] for p in position[source]], dtype=int)
        if (len(sites) != ref["models"][source]["common"]["all"]["maxima"]
                or len(np.unique(sites)) != len(sites) or (sites < 0).any() or not common[sites].all()):
            raise ValueError("inconsistent common peaks")
        if len(sites):
            np.testing.assert_allclose(values[source][sites], [r["rates"] for r in peaks[source]],
                                       rtol=0, atol=1.e-9)
        output["at_peaks"][source] = paired(values["l"][sites], values["q"][sites])
        sample[source] = [dict(xyz=r["xyz"], density=r["density"], l=values["l"][i].tolist(),
                               q=values["q"][i].tolist()) for r,i in zip(peaks[source], sites)]
    Path("flow.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    with gzip.open("matched.json.gz", "wt") as f:
        json.dump(sample, f, allow_nan=False)


if __name__ == "__main__":
    main(int(sys.argv[1]))
