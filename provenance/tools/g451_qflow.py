"""Gas motion and relative peculiar gravity on the G451 periodic base grid.

D measures the instantaneous expansion of the gas in units of H. C is the
inward moment of the peculiar gravity field in units of H^2. We measure
the two independently. The apertures label comoving positions.
"""
from pathlib import Path
import json

import h5py
import numpy as np

from g451_box_expansion import census
from g451_expansion import N, SHAPE, restrict
from ramses_snapshot_units import physical_units, expansion_kinematics, M_PER_KPC
from zoom_paired_ages import read_info


RADII = (2, 4)
ANCHORS = {"g451": [126, 126, 127], "q_parent": [190, 234, 38]}


def sphere(radius):
    offsets = np.indices((2*radius+1,)*3).reshape(3, -1).T - radius
    return offsets[(offsets**2).sum(axis=1) <= radius**2]


def maps(fields, dx, H, offsets):
    """Inputs have a common system of length, mass and time units."""
    if not (H > 0 and dx > 0 and fields.shape[0] == 7):
        raise ValueError("Invalid clock, length or fields")
    density, D = census(fields[:4], dx, H, offsets=offsets)
    # The same moment applied to g with H^2 returns 1 - C.
    check, outward = census(fields[[0, 4, 5, 6]], dx, H**2, offsets=offsets)
    np.testing.assert_allclose(density, check, rtol=1.e-12, atol=0)
    return density, D, 1 - outward


def direct(fields, xyz, dx, H, offsets):
    data = fields[(slice(None), *((xyz + offsets) % fields.shape[1:]).T)].T
    mass = data[:, 0]
    r = dx*(offsets - np.average(offsets, weights=mass, axis=0))
    relative = data[:, 1:] - np.average(data[:, 1:], weights=mass, axis=0)
    moment = mass @ (r*r).sum(axis=1)
    change = mass @ (r*relative[:, :3]).sum(axis=1)
    force = mass @ (r*relative[:, 3:]).sum(axis=1)
    return mass.mean(), 1 + change/(H*moment), -force/(H**2*moment)


def read_fields(path, z):
    summary = json.loads((path.parents[1]/"summary.json").read_text())
    assert summary["model"] == "q" and summary["checkpoint_bytes"] == path.stat().st_size
    assert all(summary[k] == 0 for k in ("particles", "active_stars", "cumulative_births", "sinks"))
    meta = read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    with h5py.File(path, "r") as f:
        h = f["header"].attrs
        assert h["qumond_force_enabled"].item() == 1
        assert h["qumond_source_generation"].item() == h["nstep_coarse"].item() == summary["step"]
        assert summary["step"] == meta["nstep_coarse"] == {39: 779, 29: 959}[z]
        assert [h[k].item() for k in ("levelmin", "nlevelmax", "nboundary", "boxlen")] == [8, 20, 0, 1]
        a, h0, om, ob, box = [h[k].item() for k in ("aexp", "h0", "omega_m", "omega_b", "boxlen_ini")]
        np.testing.assert_allclose([a, h0, om, a, a],
            [meta["aexp"], meta["H0"], meta["omega_m"], 1/(z+1), summary["aexp"]], rtol=1.e-11, atol=0)
        np.testing.assert_allclose([h0, om, ob, box], [67.36, .0493017, .0493017, 25.], rtol=1.e-6, atol=0)
        fields = restrict(f, summary, with_gravity=True)
    units = physical_units(path, a, box, h0, om)
    hubble, _ = expansion_kinematics(a, h0, om, meta["omega_l"], meta["omega_k"])
    fields[1:] /= fields[0]
    fields[0] *= om/ob
    # Use proper kpc and seconds for both velocity and force moments.
    fields[1:4] *= units.box_kpc/units.time_seconds
    fields[4:] *= units.box_kpc/units.time_seconds**2
    assert np.isfinite(fields).all()
    return fields, units.box_kpc/N, hubble*1000/M_PER_KPC


def position(x):
    return [int(i) for i in np.unravel_index(x.argmin(), x.shape)]


def sample(values, point):
    return dict(zip(("density", "D", "C"), (float(x[tuple(point)]) for x in values)))


def counts(two, four, inside):
    d2, d4, c2, c4 = two[1], four[1], two[2], four[2]
    shrinking = (d2 < 0) & (d4 < 0)
    slow = (d2 < 1) & (d4 < 1)
    compressive = (c2 > 0) & (c4 > 0)
    flags = {"slower": slow, "inward": compressive, "slower_inward": slow & compressive,
             "contracting": shrinking, "contracting_inward": shrinking & compressive,
             "faster_outward": (d2 > 1) & (d4 > 1) & (c2 < 0) & (c4 < 0)}
    def table(mask):
        return dict(centres=int(mask.sum()), **{k: int((mask & v).sum()) for k, v in flags.items()})
    return {"inside": table(inside), "outside": table(~inside)}, flags


def audit_epoch(path, z, inside, ref):
    data, dx, H = read_fields(path, z)
    scales, report = {}, {}
    for radius in RADII:
        offsets = sphere(radius)
        values = scales[radius] = maps(data, dx, H, offsets)
        rho, d, c = values
        points = dict(ANCHORS, slowest=position(d), densest=position(-rho), strongest=position(-c),
                      origin=[0, 0, 0], corner=[N-1]*3)
        sites = {}
        for key, xyz in points.items():
            raw = direct(data, xyz, dx, H, offsets)
            row = sample(values, xyz)
            np.testing.assert_allclose(list(row.values()), raw, rtol=2.e-11, atol=3.e-12)
            sites[key] = dict(xyz=xyz, **row)
            if z == 39 and key in ANCHORS:
                archived = ref["expansion"]["q"]["sites"][f"{key}_{radius}"]
                np.testing.assert_allclose(raw[:2], [archived["mean_over_cosmic"], archived["proper_over_H"]],
                                           rtol=2.e-11, atol=2.e-12)
        if z == 39 and radius == 4:
            prior = ref["volume"]["results"]["q"]
            np.testing.assert_allclose([d.min(), d.max(), d.mean()],
                [prior["D"][name] for name in ("minimum", "maximum", "mean")], rtol=1.e-11, atol=0)
            assert prior["contracting"] == int((d < 0).sum())
        report[radius] = dict(radius_proper_kpc=dx*radius, cells=len(offsets), sites=sites,
                              contracting=int((d < 0).sum()), min_D_inside=float(d[inside].min()),
                              max_C_inside=float(c[inside].max()), min_abs_D=float(np.min(np.abs(d))),
                              min_abs_C=float(np.min(np.abs(c))))
        print("z", z, "radius", radius, "minimum D", d.min(), "maximum C", c.max(), flush=True)
    table, flags = counts(scales[2], scales[4], inside)
    # Store only the two explicitly defined classifications for the time comparison.
    return dict(radii=report, both=table, H_kms_kpc=H*M_PER_KPC/1000), (
        flags["slower_inward"], flags["contracting"])


def transitions(before, after):
    n0, n1 = int(before.sum()), int(after.sum())
    persist = int((before & after).sum())
    return dict(both_times=persist, only_z39=n0-persist, only_z29=n1-persist,
                neither=int(before.size-n0-n1+persist))


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ref = json.loads(Path("measurements.json").read_text())["fixed_sites"]
    assert ref["centres"] == ANCHORS
    cells = np.genfromtxt("parent_cells.csv.gz", names=True, delimiter=",")
    xyz = np.column_stack([cells[k] for k in ("ix", "iy", "iz")]).astype(int)
    assert len(xyz) == 2015 and np.all((xyz >= 0) & (xyz < N))
    inside = np.zeros(SHAPE, dtype=bool)
    inside[tuple(xyz.T)] = True
    assert inside.sum() == 2015 and np.rint(xyz.mean(axis=0)).tolist() == ANCHORS["g451"]
    paths = Path("snapshots.txt").read_text().splitlines()
    output = {}
    for z, p in zip((39, 29), paths, strict=True):
        output[z], flags = audit_epoch(Path(p), z, inside, ref)
        if z == 39:
            prev = flags
    changes = {k: transitions(before, after) for k, before, after in
               zip(("slower_inward", "contracting"), prev, flags, strict=True)}
    result = dict(model="q", shape=SHAPE, epochs=output, same_comoving_centres=changes)
    Path("flow.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
