"""Link the final G451 parent halo and inner aperture to earlier HOP groups."""

import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.io import FortranFile

from lcdm_z0_center_sensitivity import m200c_at_center, periodic_delta
from ramses_snapshot_units import CRITICAL_DENSITY_H1
from zoom_paired_ages import read_info


def load_epoch(snapshot, tag_file, row_map, epoch):
    info = read_info(snapshot.with_name("info_" + snapshot.stem[-5:] + ".txt"))
    with h5py.File(snapshot, "r") as handle:
        attrs = handle["header"].attrs
        names = ("aexp", "boxlen", "boxlen_ini", "h0", "omega_m")
        a, box, width, h0, omega_m = (np.asarray(attrs[k]).item() for k in names)
        np.testing.assert_allclose([a, box, width, h0, omega_m], [epoch, 1., 25., 67.36, .315],
                                   rtol=1.e-6, atol=0)
        np.testing.assert_allclose([a, h0, omega_m], [info[k] for k in ("aexp", "H0", "omega_m")],
                                   rtol=1.e-12, atol=0)
        np.testing.assert_allclose(omega_m + info["omega_l"], 1., rtol=1.e-6)
        assert info["omega_k"] == 0.
        particles = handle["particles"]
        ids = particles["identity"][:]
        if len(ids) != 256**3 or not np.array_equal(ids, np.load(row_map, mmap_mode="r")):
            raise ValueError("The HOP row IDs do not match the collisionless parent")
        if not np.all(particles["mass"][:] == 1. / len(ids)):
            raise ValueError("Nonuniform particle masses in the parent")
        xyz = np.column_stack([particles[f"x_{j}"][:] for j in (1, 2, 3)]).astype(np.float64)
    if not np.all(np.isfinite(xyz) & (xyz >= 0.) & (xyz < 1.)):
        raise ValueError("Invalid position in the periodic parent")
    with FortranFile(tag_file) as handle:
        n, ngroups = handle.read_ints(np.int32)
        tags = handle.read_ints(np.int32)
    if n != len(ids) or len(tags) != n or not np.all((tags >= -1) & (tags < ngroups)):
        raise ValueError("Invalid HOP tags")
    h = h0 / 100.
    rho0 = CRITICAL_DENSITY_H1 * h**2
    return dict(ids=ids, xyz=xyz, tags=tags, aexp=a, box_mpc=a*width/h,
                particle_mass_msun=omega_m*rho0*(width/h)**3/n,
                rho_crit_msun_mpc3=rho0*(omega_m/a**3+info["omega_l"]))


def selected_ids(ids, n, selection_name):
    if len(ids) != n or len(np.unique(ids)) != n:
        raise ValueError(f"Unexpected size of {selection_name}")
    return np.asarray(ids)


def ranked_groups(tags, member):
    """Order the same final-epoch cohort by overlap, including ungrouped counts."""
    unique, counts = np.unique(tags[member], return_counts=True)
    rows = [dict(group_id=int(k), shared_particles=int(n))
            for k, n in zip(unique, counts, strict=True) if k >= 0]
    rows.sort(key=lambda row: (-row["shared_particles"], row["group_id"]))
    return dict(ranked=rows, ungrouped=int(np.count_nonzero(member & (tags == -1))))


def profile(data, group, cohorts):
    group_mask = data["tags"] == group
    members = data["xyz"][group_mask]
    phase = 2*np.pi*members
    centre = (np.arctan2(np.sin(phase).sum(axis=0), np.cos(phase).sum(axis=0))/(2*np.pi)) % 1.
    xyz, box = data["xyz"], data["box_mpc"]
    # The existing spherical-overdensity routine searches a 1 Mpc sphere.
    # Restrict one Cartesian coordinate before evaluating the full distance.
    dx = np.abs(xyz[:, 0] - centre[0])
    nearby = np.minimum(dx, 1. - dx) <= 1. / box
    local_xyz, local_ids = xyz[nearby], data["ids"][nearby]
    mass = data["particle_mass_msun"]
    radius = m200c_at_center(local_xyz, centre, box, mass, data["rho_crit_msun_mpc3"])
    delta = periodic_delta(local_xyz, centre)
    inside = np.einsum("ij,ij->i", delta, delta) <= (radius["r200c_mpc"]/box)**2
    in_ids = local_ids[inside]
    overlap = {k: int(np.count_nonzero(np.isin(in_ids, v))) for k, v in cohorts.items()}
    return dict(group_id=group, member_count=len(members), member_mass_msun=len(members)*mass,
                centre_box=centre.tolist(), enclosed_particles=int(inside.sum()),
                cohort_counts_in_r200c=overlap, **radius)


def write(path, result):
    with path.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


def analyse(data, cohorts):
    overlap = {}
    for name in ("halo", "inner"):
        ids = cohorts[name]
        match = np.isin(data["ids"], ids)
        if match.sum() != len(ids):
            raise ValueError(f"Parent snapshot lost {name} cohort IDs")
        overlap[name] = ranked_groups(data["tags"], match)
        overlap[name]["cohort_count"] = len(ids)
    groups = sorted({v["ranked"][0]["group_id"] for v in overlap.values() if v["ranked"]})
    a = data["aexp"]
    return dict(aexp=a, redshift=1/a-1, particle_mass_msun=data["particle_mass_msun"],
                overlap=overlap, profiles=[profile(data, g, cohorts) for g in groups])


def reference(data, out):
    c = json.loads((out / "centres.json").read_text())
    halo, = [row for row in c["candidates"] if row["group_id"] == 451]
    anchor, = [row for row in halo["centers"] if row["center_method"] == "hop_circular_mean"]
    with (out / "inner_membership.csv").open() as stream:
        table = csv.DictReader(stream)
        centres = table.fieldnames[2:]
        assert len(centres) == 5
        inner = [int(row["parent_id"]) for row in table
                 if row["group"] == "451" and all(row[key] == "1" for key in centres)]
    delta = periodic_delta(data["xyz"], np.asarray(anchor["center_box"]))
    at_final = np.einsum("ij,ij->i", delta, delta) <= (anchor["r200c_mpc"]/data["box_mpc"])**2
    with np.load(out / "traces.npz", allow_pickle=False) as traces:
        traced = selected_ids(traces["g451_r3_ids"], 2015, "trace")
    cohorts = dict(halo=selected_ids(data["ids"][at_final], 1341, "final halo"),
                   inner=selected_ids(inner, 175, "inner"),
                   trace=traced)
    assert np.isin(cohorts["halo"], traced).all() and np.isin(cohorts["inner"], cohorts["halo"]).all()
    report = analyse(data, cohorts)
    one, = report["profiles"]
    if one["group_id"] != 451 or one["enclosed_particles"] != 1341 or not one["crossing_bracketed"]:
        raise ValueError("The final HOP group or spherical aperture did not reproduce")
    np.testing.assert_allclose([one["r200c_mpc"], one["m200c_msun"]],
                               [anchor["r200c_mpc"], anchor["m200c_msun"]], rtol=1.e-8)
    np.savez(out / "cohorts.npz", **cohorts)
    write(out / "z0.json", report)


if __name__ == "__main__":
    mode, values = sys.argv[1], sys.argv[2:]
    snapshot, tags, ids, out = map(Path, values)
    epochs = {"reference": 1., "z4": .2, "z1": .5}
    data = load_epoch(snapshot, tags, ids, epochs[mode])
    if mode == "reference":
        reference(data, out)
    else:
        with np.load(out / "cohorts.npz", allow_pickle=False) as stream:
            cohorts = {key: stream[key] for key in ("halo", "inner", "trace")}
        write(out / f"{mode}.json", analyse(data, cohorts))
