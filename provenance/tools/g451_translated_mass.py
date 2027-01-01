"""Gas in the original G451 cells translated by the measured motion of the tracer."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import h5py
import numpy as np

from g451_region_history import registration
from g451_tracer import BOX, N, evolved
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates


def deposit(lookup, totals, pos, scale, density, shift):
    """Integrate constant AMR leaves over translated disjoint base cells.

    Input positions are integer lower corners in leaf units. Shift is in
    base cells. Map the gas by the *negative* shift. Only leaves straddling
    an output plane need to be split, once per axis, inside the central crop.
    """
    offset, rem = np.divmod(-np.asarray(shift, dtype=float) * scale, 1.)
    lower = pos + offset.astype(np.int64)
    base = lower // scale
    key = (base[:, 0] * N + base[:, 1]) * N + base[:, 2]
    source = np.arange(len(pos))
    vol = np.full(len(pos), 1. / scale**3)
    for axis, stride in enumerate((N*N, N, 1)):
        if not rem[axis]:
            continue
        j = np.flatnonzero(lower[source, axis] % scale == scale - 1)
        if len(j):
            upper_vol = vol[j] * rem[axis]
            vol[j] -= upper_vol
            key = np.concatenate([key, key[j] + stride])
            source = np.concatenate([source, source[j]])
            vol = np.concatenate([vol, upper_vol])
    # Use the common flat index only for a crop away from periodic faces.
    if np.any(base < 0) or np.any(base >= N-1):
        raise ValueError("Subvolume reaches a periodic face")
    index = lookup.ravel()[key]
    ok = index >= 0
    dst, weights = index[ok], vol[ok]
    totals[0] += np.bincount(dst, weights, minlength=totals.shape[1])
    totals[1] += np.bincount(dst, weights*density[source[ok]], minlength=totals.shape[1])


def integrate(path, cells, shifts, summary):
    """Read all gas, including leaves without tracer, even in the translated apertures."""
    pad = 1 + int(np.ceil(np.max(np.abs(list(shifts.values())))))
    low, high = cells.min(axis=0)-pad, cells.max(axis=0)+pad+1
    if np.any(low <= pad) or np.any(high >= N-pad):
        raise ValueError("G451 crop and displacement must fit inside the box")
    lookup = np.full((N,)*3, -1, np.int32)
    lookup[tuple(cells.T)] = np.arange(len(cells))
    totals = {name: np.zeros((2, len(cells))) for name in shifts}
    count = 0
    with h5py.File(path) as f:
        h = f["header"].attrs
        if h["nstep_coarse"].item() != summary["step"] or h["levelmin"].item() != 8:
            raise ValueError("Unregistered epoch or base grid")
        mean = h["omega_b"].item() / h["omega_m"].item()
        for level in range(8, int(h["nlevelmax"].item())+1):
            key = f"level_{level}"
            if key not in f["amr"]:
                continue
            mesh, gas = f["amr"][key], f["hydro"][key]
            scale = 2**(level-8)
            for i in range(0, len(mesh["xg_1"]), 32768):
                sl = slice(8*i, 8*(i+32768))
                flags = mesh["son_flag"][sl]
                if not np.all((flags == 0) | (flags == 1)):
                    raise ValueError("Unexpected AMR flags")
                leaf = np.flatnonzero(flags == 0)
                count += len(leaf)
                if not len(leaf):
                    continue
                xyz = np.column_stack([mesh[f"xg_{d}"][i:i+32768] for d in (1, 2, 3)])
                pos = 2*grid_parent_coordinates(xyz, level)[leaf//8] + CHILD_BITS[leaf%8]
                near = ((pos >= scale*low) & (pos < scale*high)).all(axis=1)
                if not near.any():
                    continue
                rho = gas["uold_1"][sl][leaf[near]] / mean
                if not np.all(np.isfinite(rho) & (rho > 0)):
                    raise ValueError("Invalid gas density")
                pos = pos[near]
                for name, shift in shifts.items():
                    deposit(lookup, totals[name], pos, scale, rho, shift)
    if count != summary["leaves"]:
        raise ValueError("Leaf count differs from the writer")
    for volume, mass in totals.values():
        np.testing.assert_allclose(volume, 1., atol=5.e-12, rtol=0)
        if not np.all(mass > 0):
            raise ValueError("Empty aperture")
    return {name: mass for name, (_, mass) in totals.items()}


def centre(path, model):
    return evolved(path, model).row


def comparisons(initial, sampled, subset):
    """Sum masses before forming ratios. Use the same initial denominator in every frame."""
    values = {}
    for model in "lq":
        start = initial[model][subset]
        total = start.sum()
        values[model] = {frame: float(mass[subset].sum()/total - 1.)
                         for frame, mass in sampled[model].items()}
    for_same_frame = {frame: values["q"][frame]-values["l"][frame]
                      for frame in ("fixed", "l", "q")}
    return dict(cells=int(subset.sum()), fractional_change=values,
                q_minus_l_common_shift=for_same_frame,
                q_minus_l_individual_shifts=values["q"]["q"]-values["l"]["l"])


def main():
    stage, left, right = Path("snapshots.txt").read_text().split()
    paths = {"l": Path(left), "q": Path(right)}
    initial_tag = json.loads(Path("history.json").read_text())["initial"]["models"]
    ids, cells, masks, start = registration()
    known = np.genfromtxt("sample.csv.gz", delimiter=",", names=True, dtype=None, encoding="ascii")
    np.testing.assert_array_equal(known["parent_id"], ids)
    summaries = {m: json.loads((p.parents[1]/"summary.json").read_text()) for m, p in paths.items()}
    with ProcessPoolExecutor(2) as workers:
        futures = {m: workers.submit(centre, p, m) for m, p in paths.items()}
        centres = {m: job.result() for m, job in futures.items()}
        np.testing.assert_allclose(centres["l"]["aexp"], centres["q"]["aexp"], rtol=1.e-11, atol=0)
        shifts = {"fixed": np.zeros(3)}
        for m, row in centres.items():
            ref = initial_tag[m]
            np.testing.assert_allclose(row["tracer_mass_code"], ref["tracer_mass_code"], rtol=1.e-6, atol=0.)
            shifts[m] = (np.array(row["centre_cMpc_h"]) - ref["centre_cMpc_h"]) * N/BOX
        futures = {m: workers.submit(integrate, p, cells, shifts, summaries[m]) for m, p in paths.items()}
        sampled = {m: job.result() for m, job in futures.items()}

    for m in paths:
        np.testing.assert_allclose(sampled[m]["fixed"], known[f"{m}_{stage}"], rtol=2.e-12, atol=1.e-14)
    details = {"parent_id": ids, "inner": masks["intersection"].astype(int)}
    for m in paths:
        details[f"{m}_initial"] = start[m]
        details.update({f"{m}_{k}": v for k, v in sampled[m].items()})
    np.savetxt("cells.csv.gz", np.column_stack(list(details.values())), header=",".join(details),
               delimiter=",", comments="", fmt=["%d", "%d"] + ["%.17g"]*(len(details)-2))
    answer = dict(stage=stage, redshift=centres["l"]["redshift"],
                  tracer_motion_ckpc_h={m: (shifts[m]*BOX*1000/N).tolist() for m in paths},
                  tracer=centres, regions={key: comparisons(start, sampled, masks[key])
                                          for key in ("full", "intersection")},
                  scope="The translated apertures use the centroid of the entire buffered gas tracer. "
                        "Mass includes all gas. Translation does not follow individual fluid elements.")
    Path("result.json").write_text(json.dumps(answer, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
