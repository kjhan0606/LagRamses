"""G451 local gas maxima before and after the cosmic mean density cut."""
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage

from g451_gas_wells import N, crop, lattice, peaks
from g451_well_history import domain, load


def expansion(block, dx, hubble, velocity_unit):
    """Fit the mass weighted proper radial rate in spheres of 2 and 4 L12 cells."""
    if block.shape[:3] != (9, 9, 9) or min(dx, hubble, velocity_unit) <= 0:
        raise ValueError("wrong aperture or unit")
    xyz, d2, _ = lattice(4)
    result = []
    for r in (2, 4):
        sel = d2 <= r*r
        gas = block[sel, :4]
        m = gas[:, 0]
        if not np.isfinite(gas).all() or (m <= 0).any():
            raise ValueError("incomplete or invalid core")
        v = gas[:, 1:4] / m[:, None] * velocity_unit
        bulk = np.average(v, axis=0, weights=m)
        x = xyz[sel] * dx
        proper = v - bulk + hubble*x
        ratio = np.dot(m, np.sum(x*proper, axis=1)) / (hubble*dx**2*np.dot(m, d2[sel]))
        result.append(float(ratio))
    if not np.isfinite(result).all():
        raise ValueError("invalid expansion")
    return result


def search(data, trace, origin, meta):
    """Vary only the mean cut. Require coverage of all 11 cubed contributing cells."""
    rho = data[..., 0] * (meta["omega_m"]/meta["omega_b"])
    covered = data[..., 10] == 1
    baseline, counts = peaks(rho, trace, covered)
    region = trace & ndimage.minimum_filter(covered, size=11, mode="constant", cval=0)
    if not region.any():
        raise ValueError("no searchable cells")
    smooth = ndimage.uniform_filter(rho, size=3, mode="constant")
    maxima = region & (smooth == ndimage.maximum_filter(smooth, size=9, mode="constant"))
    rows = []
    above = []
    for pos in np.argwhere(maxima):
        values = smooth[crop(pos, 4)].ravel()
        centre = smooth[tuple(pos)]
        runner_up = np.partition(values, -2)[-2]
        if centre <= runner_up:
            continue
        if centre > 1:
            above.append(tuple(pos))
        rates = expansion(data[crop(pos, 4)], meta["box_kpc"]/N, meta["H_kms_kpc"],
                          meta["velocity_unit_kms"])
        rows.append(dict(xyz=(pos+origin).tolist(), density=float(centre), gap=float(centre-runner_up),
                         rates=rates))
    if (above != [tuple(site) for site in baseline] or counts["searchable_cells"] != region.sum()
            or counts["above_mean"] != (region & (smooth > 1)).sum()):
        raise ValueError("selection does not reproduce the original search")
    # Boolean indexing uses the same C order for both models. Only the trace survives.
    return dict(rows=rows, baseline=counts, meta=meta, eligible=region[trace], density=smooth[trace])


def summarize(rows):
    def stats(group):
        return dict(maxima=len(group),
                    contracting_r2=sum(row["rates"][0] < 0 for row in group),
                    contracting_r4=sum(row["rates"][1] < 0 for row in group),
                    contracting_both=sum(max(row["rates"]) < 0 for row in group),
                    slower_than_hubble_both=sum(max(row["rates"]) < 1 for row in group),
                    min_rate_r2=min((row["rates"][0] for row in group), default=None),
                    min_rate_r4=min((row["rates"][1] for row in group), default=None),
                    min_peak_gap=min((row["gap"] for row in group), default=None))
    return dict(all=stats(rows), above_mean=stats([r for r in rows if r["density"] > 1]),
                at_or_below_mean=stats([r for r in rows if r["density"] <= 1]))


def combine(reports, origin, trace):
    if set(reports) != {"l", "q"}:
        raise ValueError("both models required")
    common = reports["l"]["eligible"] & reports["q"]["eligible"]
    if not common.any():
        raise ValueError("no common search region")
    mask = np.zeros_like(trace)
    mask[trace] = common
    result = dict(traced=int(trace.sum()), common=int(common.sum()), models={})
    for branch, info in reports.items():
        rows = info["rows"]
        for r in rows:
            r["common"] = bool(mask[tuple(np.asarray(r["xyz"])-origin)])
        shared = [r for r in rows if r["common"]]
        values = info["density"][common]
        result["models"][branch] = dict(meta=info["meta"], baseline=info["baseline"],
            original=summarize(rows), common=summarize(shared), common_above_mean=int((values > 1).sum()),
            common_max_density=float(values.max()), common_min_density=float(values.min()))
    return result


def fixed_site(data, origin, trace, meta, xyz):
    """Sample a fixed comoving position irrespective of local peak selection."""
    pos = np.asarray(xyz, dtype=int) - origin
    out = dict(xyz=list(xyz), covered=False)
    if np.any(pos < 5) or np.any(pos + 5 >= trace.shape) or not trace[tuple(pos)]:
        return out
    if not np.all(data[crop(pos, 5)][..., 10] == 1):
        return out
    dx = meta["box_kpc"]/N
    density = data[crop(pos, 1)][..., 0].mean()*meta["omega_m"]/meta["omega_b"]
    rates = expansion(data[crop(pos, 4)], dx, meta["H_kms_kpc"], meta["velocity_unit_kms"])
    return dict(out, covered=True, density=float(density), radii_proper_kpc=[2*dx, 4*dx],
                rates=rates, contracting_both=max(rates) < 0)


def main(epoch):
    if epoch not in (39, 29, 24):
        raise ValueError("no registered epoch")
    cells = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    if len(cells) != 2015:
        raise ValueError("incomplete parent cells")
    origin, trace = domain(np.column_stack([cells[key] for key in ("ix", "iy", "iz")]).astype(int))
    reports = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        branch, name = line.split()
        if branch in reports or branch not in ("l", "q"):
            raise ValueError("wrong model")
        path = Path(name)
        if epoch in (29, 24):
            from g451_rank_epoch import verify_output
            if verify_output(path.parents[1], branch) != path:
                raise ValueError("wrong writer")
        data, meta = load(path, branch, origin, trace.shape)
        np.testing.assert_allclose(meta["aexp"], 1/(epoch+1), rtol=1.e-11, atol=0)
        reports[branch] = search(data, trace, origin, meta)
        if epoch == 24:
            # Sole common two-aperture contraction in the z29 LCDM catalogue.
            reports[branch]["site"] = fixed_site(data, origin, trace, meta, [2066, 2019, 2000])
        del data
    result = combine(reports, origin, trace)
    result.update(redshift=epoch, radii_cells=[2, 4],
                  scope="Fixed comoving volume. Negative proper rates measure instantaneous contraction only.")
    if epoch == 24:
        result["fixed_position_from_z29_l"] = {m: r["site"] for m, r in reports.items()}
    if epoch == 39:
        check = reports["q"]["baseline"]
        if (check["searchable_cells"], check["above_mean"]) != (8248389, 0):
            raise ValueError("original QUMOND density selection not recovered")
    Path("report.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    with gzip.open("peaks.json.gz", "wt") as f:
        json.dump({m:r["rows"] for m,r in reports.items()}, f, allow_nan=False)


if __name__ == "__main__":
    main(int(sys.argv[1]))
