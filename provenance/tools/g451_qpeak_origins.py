"""Where did gas near the QUMOND parent peak originate?

Use only G451 gas fields, restricted to the periodic base grid. Lengths
are in base cell spacings. Integer coordinates label cell centres.
"""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.ndimage import map_coordinates

from g451_expansion import read, restrict, N
from lcdm_g434_trace_density import grid
from ramses_snapshot_units import M_PER_KPC, physical_units, expansion_rate_kms_per_kpc
from zoom_paired_ages import read_info

PEAK = np.array([190, 234, 38])
HALF = 24
STEPS = (160, 320, 480, 621, 779, 959)


def region(radius):
    offsets = np.indices((2*radius+1,)*3).reshape(3, -1).T - radius
    return offsets[np.sum(offsets**2, axis=1) <= radius**2]


def tile(data):
    grid_index = (PEAK[:, None] + np.arange(-HALF, HALF+1)) % N
    arr = data[(slice(None), *np.ix_(*grid_index))]
    assert arr.shape == (4,)+(2*HALF+1,)*3
    assert np.isfinite(arr).all() and arr[0].min() > 0
    return np.ascontiguousarray(arr)


def initial(seed):
    root = Path(seed["seed"])/"q/ics/level_008"
    fields = []
    for key in ("deltab", "velbx", "velby", "velbz"):
        field, offset = grid(root/("ic_"+key), 99, 8, omega_m=.0493017)
        assert field.shape == (N,)*3 and not offset.any()
        fields.append(field.T)
    data = tile(np.asarray(fields, dtype=np.float64))
    a = .01
    H = expansion_rate_kms_per_kpc(a, 67.36, .0493017, 1-.0493017, 0.)
    data[0] += 1.
    data[1:] /= H * (a*25000/.6736/N)
    return a, data


def load(item):
    step, file = item
    summary = read(file.parents[1]/"summary.json")
    meta = read_info(file.with_name("info_"+file.stem[-5:]+".txt"))
    assert summary["model"] == "q" and summary["step"] == meta["nstep_coarse"] == step
    assert summary["checkpoint_bytes"] == file.stat().st_size
    assert summary["active_stars"] == summary["sinks"] == summary["particles"] == 0
    with h5py.File(file,"r") as f:
        h = f["header"].attrs
        assert h["nstep_coarse"].item() == step and h["qumond_force_enabled"].item() == 1
        assert h["levelmin"].item() == 8 and h["nboundary"].item() == 0
        a, h0, om, ob, box = [h[k].item() for k in ("aexp","h0","omega_m","omega_b","boxlen_ini")]
        np.testing.assert_allclose([a,a,h0,om], [meta["aexp"],summary["aexp"],meta["H0"],meta["omega_m"]],
                                   atol=0, rtol=1.e-12)
        np.testing.assert_allclose([h0,om,ob,box], [67.36,.0493017,.0493017,25.], atol=0, rtol=1.e-6)
        data = tile(restrict(f,summary))
    H = expansion_rate_kms_per_kpc(a,h0,om,meta["omega_l"],meta["omega_k"])
    units = physical_units(file,a,box,h0,om)
    data[1:] /= data[0]
    # v_pec/(H * proper cell length) gives dx_cell/d ln(a).
    data[1:] *= N * M_PER_KPC / (1000 * H * units.time_seconds)
    data[0] *= om/ob
    return a, data


def sampler(field, points):
    loc = points.T + HALF
    if not (np.all(loc >= 0.) and np.all(loc <= 2*HALF)):
        raise ValueError("Path outside local volume")
    return np.column_stack([map_coordinates(v,loc,order=1,prefilter=False) for v in field[1:]])


def backtrace(points, history, steps):
    """Explicit trapezoidal rule for trilinear, piecewise linear-in-ln(a) rates."""
    times = np.log([a for a, _ in history])
    if not (steps > 0 and np.all(np.diff(times) > 0)):
        raise ValueError("Invalid time sequence")
    points = points.copy()
    for k in reversed(range(1, len(times))):
        h = (times[k]-times[k-1])/steps

        def velocity(x, f):
            lo, hi = history[k-1][1], history[k][1]
            if f == 0:
                return sampler(lo, x)
            if f == 1:
                return sampler(hi, x)
            return (1-f)*sampler(lo, x) + f*sampler(hi, x)

        for i in reversed(range(steps)):
            start = velocity(points, (i+1)/steps)
            end = velocity(points - h*start, i/steps)
            points -= .5*h*(start + end)
    if not np.all(np.abs(points) <= HALF):
        raise ValueError("Invalid origin")
    return points


def points_for(rho, radius, split):
    cells = region(radius)
    mass = rho[tuple((cells+HALF).T)]
    sub = (np.indices((split,)*3).reshape(3, -1).T+.5)/split-.5
    return (cells[:, None]+sub).reshape(-1,3), np.repeat(mass/split**3, split**3)


def mask_membership(points, centre, patch, offset, factor):
    # Coordinates refer to centres. MUSIC offsets refer to lower faces.
    anchor = np.asarray(offset, dtype=np.int64)
    if anchor.shape != (3,) or not np.array_equal(anchor, offset):
        raise ValueError("Mask offsets must be integer cell coordinates")
    index = np.floor((points+centre+.5)*factor).astype(np.int64) % (N*factor) - anchor
    inside = np.all((index >= 0) & (index < patch.shape),axis=1)
    match = np.zeros(len(inside), dtype=bool)
    match[inside] = patch[tuple(index[inside].T)] == 1
    return match


def geometry():
    reg = read("registration.json")
    goal = read("target_selection.json")
    seed = read("seed.json")
    original = np.array(reg["old_shift_xyz"])
    target = np.array(reg["new_shift_xyz"])
    recorded = np.array(goal["initial_tag"]["registered_z49_peak"])
    assert np.array_equal((PEAK-seed["shift_xyz"]+original) % N, recorded)
    centre = (recorded-original+target) % N
    start = (reg["initial_peak_old_xyz"]-original+target) % N
    np.testing.assert_array_equal(centre, [125,129,127])
    np.testing.assert_array_equal(start, [127,128,128])
    np.testing.assert_allclose((start+.5)/N, reg["shifted_peak_box"], rtol=0, atol=1.e-12)
    assert reg["radius_parent_cells"] == 6 and goal["initial_tag"]["initial_radius_parent_cells"] == 4
    template = Path("peak_root.txt").read_text().strip()
    folder = Path(template)/"zoom/ics/level_013"
    patch, offset = grid(folder/"ic_refmap",99,13,omega_m=.0493017)
    delta, ref = grid(folder/"ic_deltab",99,13,omega_m=.0493017)
    assert np.array_equal(ref,offset) and delta.shape == patch.shape == (408,)*3
    assert np.all((patch == 0) | (patch == 1))
    assert np.count_nonzero(patch) == reg["levels"]["13"]["marked_cells"] == 30114000
    assert np.isfinite(delta).all() and delta.min() > -1
    capacity = (int(np.count_nonzero(patch))+np.sum(delta,where=patch==1,dtype=np.float64))/32**3
    return seed, goal["tag_diagnostics"], (centre, start, patch.T, offset), float(capacity)


def assess(points, weight, layout):
    centre, start, patch, offset = layout
    marked = mask_membership(points, centre, patch, offset, 32)
    old = np.sum((np.floor(points+centre+.5)-start)**2, axis=1) <= 16
    radius = np.linalg.norm(points+centre-start, axis=1)
    order = np.argsort(radius)
    cumulative = np.cumsum(weight[order])
    idx = np.searchsorted(cumulative,[.9*cumulative[-1],.99*cumulative[-1]])
    return dict(mask_fraction=float(weight[marked].sum()/weight.sum()),
                tag_fraction=float(weight[old].sum()/weight.sum()),
                distance_p90_p99_max=[*radius[order[idx]].tolist(), float(radius.max())])


def measure(history, radius, layout, split, steps):
    points, mass = points_for(history[-1][1][0], radius, split)
    origins = backtrace(points,history,steps)
    return assess(origins,mass,layout)


def main():
    if not __debug__:
        raise SystemExit("The run requires assertions")
    seed, tag, layout, capacity = geometry()
    history = [initial(seed)]
    paths = [Path(p) for p in Path("snapshots.txt").read_text().splitlines()]
    assert len(paths) == 6
    with ProcessPoolExecutor(max_workers=2) as pool:
        for step, result in zip(STEPS,pool.map(load,zip(STEPS,paths)),strict=True):
            print("Read step",step,"a",result[0],flush=True)
            history.append(result)
    np.testing.assert_allclose(history[-1][0],1/30,rtol=1.e-11,atol=0)
    reference = read("expansion.json")["epochs"]
    paired = read("measurements.json")["fixed_sites"]["expansion"]["q"]
    ages = [reference[k]["q"] for k in ("seed","epoch","resume","extend","step621")] + [paired]
    for (a, fields), prior in zip(history[:6], ages,strict=True):
        np.testing.assert_allclose(a,prior["aexp"],rtol=1.e-11,atol=0)
        for radius in (2,4):
            cells = region(radius)
            rho = fields[0][tuple((cells+HALF).T)]
            np.testing.assert_allclose(rho.mean(),prior["sites"][f"q_parent_{radius}"]["mean_over_cosmic"],
                                       rtol=1.e-11,atol=0)
    report = dict(steps=STEPS, scale_factors=[v[0] for v in history], mask_mass_parent_units=capacity,
                  later_peak_xyz=layout[0].tolist(), initial_peak_xyz=layout[1].tolist(), apertures=[])
    for n in (4,6):
        series = history[:n+1]
        for radius in (2,4):
            points, weights = points_for(series[-1][1][0],radius,4)
            row = dict(step=STEPS[n-1], radius=radius, density_over_mean=float(weights.sum()/len(region(radius))),
                       aperture_mass_parent_units=float(weights.sum()),
                       no_motion=assess(points,weights,layout),
                       primary=measure(series,radius,layout,4,4),
                       finer_time=measure(series,radius,layout,4,8),
                       finer_space=measure(series,radius,layout,8,4),
                       # Omit alternating intermediate outputs, preserving the two endpoints.
                       coarse_cadence=measure(series[::2],radius,layout,4,4))
            if n == 4:
                entry, = [c for c in tag["candidate_apertures"]
                          if c["center_xyz"] == [250,255,248] and c["radius_parent_cells"] == radius]
                row["uniform_parent"] = dict(a=tag["aexp"],fraction=entry["tagged_mass_fraction"],
                                             invalid_fraction_mass=entry["invalid_fraction_mass"])
            report["apertures"].append(row)
            print(row,flush=True)
    Path("origins.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
