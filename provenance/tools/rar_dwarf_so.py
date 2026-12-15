#!/usr/bin/env python3
"""Estimate provisional 200c masses for z=0 HOP halo candidates.

The HOP circular-mean center is retained as the centering convention.  Mass
profiles use every one-fluid particle around each selected center, not only
the particles assigned to that HOP group.  This is a screening catalogue,
not a converged halo profile or a zoom-target approval.
"""
import csv
import json
import math
import sys
from pathlib import Path

import h5py
import numpy as np
from scipy.io import FortranFile
from scipy.spatial import cKDTree


snapshot, catalog_path, tags_path, ids_path, out = map(Path, sys.argv[1:6])
MIN_HOP_PARTICLES = 100
MIN_HOP_MASS_MSUN = 0.
MAX_HOP_MASS_MSUN = 2.0e12
QUERY_RADIUS_MPC = 1.0
def scalar(attrs, name):
    return float(np.asarray(attrs[name]).item())


with h5py.File(snapshot, "r") as handle:
    header = handle["header"].attrs
    particles = handle["particles"]
    aexp = scalar(header, "aexp")
    box_code = scalar(header, "boxlen")
    box_mpc_h = scalar(header, "boxlen_ini")
    omega_m = scalar(header, "omega_m")
    h = scalar(header, "h0") / 100.0
    n = len(particles["identity"])
    if (abs(aexp - 1.0) > 1.0e-8 or abs(box_code - 1.0) > 1.0e-12
            or abs(box_mpc_h - 25.0) > 1.0e-4 or abs(omega_m - 0.315) > 1.0e-6
            or abs(h - 0.6736) > 1.0e-4 or n not in (256**3,512**3)):
        raise ValueError("unexpected z=0 parent snapshot or cosmology")

    id_by_row = np.load(ids_path, mmap_mode="r")
    if id_by_row.shape != (n,):
        raise ValueError("HOP row-to-ID map has wrong dimensions")
    if id_by_row.dtype.kind not in "iu" or id_by_row.min()!=1 or id_by_row.max()!=n or not np.all(
            np.bincount(id_by_row.astype(np.int64,copy=False))[1:]==1):
        raise ValueError("Expected a full ID permutation")
    identity = particles["identity"]
    mass_ds = particles["mass"]
    expected_code_mass = 1.0 / n
    for start in range(0, n, 1_048_576):
        stop = min(n, start + 1_048_576)
        if not np.array_equal(identity[start:stop], id_by_row[start:stop]):
            raise ValueError("HOP row-to-ID map does not match the z=0 snapshot")
        if np.any(particles["ptypep"][start:stop]!=0):
            raise ValueError("Unexpected non-DM particles")
        mass = np.asarray(mass_ds[start:stop])
        if not np.isfinite(mass).all() or not np.all(mass == expected_code_mass):
            raise ValueError("parent is not the expected equal-mass one-fluid run")

    xyz_code = np.column_stack([particles[f"x_{axis}"][:] for axis in (1, 2, 3)])
    if (not np.isfinite(xyz_code).all() or np.any(xyz_code < 0.0)
            or np.any(xyz_code >= 1.0)):
        raise ValueError("invalid periodic particle coordinates")

box_mpc = box_mpc_h / h
xyz = np.ascontiguousarray(xyz_code * box_mpc, dtype=np.float64)
rho_crit_msun_mpc3 = 2.77536627e11 * h**2
particle_mass_msun = omega_m * rho_crit_msun_mpc3 * box_mpc**3 / n
threshold_msun_mpc3 = 200.0 * rho_crit_msun_mpc3

with FortranFile(tags_path, "r") as stream:
    tag_header = stream.read_ints(np.int32)
    tags = stream.read_ints(np.int32)
if len(tag_header) != 2 or int(tag_header[0]) != n or len(tags) != n:
    raise ValueError("HOP tag dimensions do not match the snapshot")
ngroups = int(tag_header[1])
if np.any((tags >= ngroups) | (tags < -1)):
    raise ValueError("invalid HOP group tag")
valid_tags = tags >= 0
counts = np.bincount(tags[valid_tags], minlength=ngroups)

with catalog_path.open(newline="") as stream:
    catalog = list(csv.DictReader(stream))
catalog_by_id = {int(row["group_id"]): row for row in catalog}
if len(catalog_by_id) != len(catalog):
    raise ValueError("duplicate HOP group IDs")
for group_id, row in catalog_by_id.items():
    if group_id < 0 or group_id >= ngroups:
        raise ValueError("catalogue group ID is outside the HOP tag range")
    if counts[group_id] != int(row["particle_count"]):
        raise ValueError("catalogue count disagrees with HOP tags")
    expected_hop_mass = counts[group_id] * particle_mass_msun
    if not math.isclose(float(row["hop_mass_msun"]), expected_hop_mass, rel_tol=1.0e-8):
        raise ValueError("catalogue member mass disagrees with particle inventory")

candidates = []
for group_id, row in catalog_by_id.items():
    count = int(row["particle_count"])
    hop_mass = float(row["hop_mass_msun"])
    if (count >= MIN_HOP_PARTICLES and MIN_HOP_MASS_MSUN <= hop_mass <= MAX_HOP_MASS_MSUN):
        candidates.append((group_id, row, count, hop_mass))
candidates.sort(key=lambda item: item[0])

tree = cKDTree(xyz, boxsize=box_mpc, compact_nodes=True, balanced_tree=True)
rows = []
for group_id, row, count, hop_mass in candidates:
    center = box_mpc * np.array(
        [float(row["x_box"]), float(row["y_box"]), float(row["z_box"])],
        dtype=np.float64,
    )
    indices = np.asarray(tree.query_ball_point(center, QUERY_RADIUS_MPC), dtype=np.int64)
    delta = xyz[indices] - center
    delta -= box_mpc * np.rint(delta / box_mpc)
    radii = np.sqrt(np.einsum("ij,ij->i", delta, delta))
    central = np.count_nonzero(radii == 0.)
    radii = np.sort(radii[radii > 0.0])
    row_out = {
        "group_id": group_id,
        "hop_particles": count,
        "hop_mass_msun": hop_mass,
        "center_x_box": float(row["x_box"]),
        "center_y_box": float(row["y_box"]),
        "center_z_box": float(row["z_box"]),
        "particles_within_query_radius": int(len(radii)),
        "query_radius_mpc": QUERY_RADIUS_MPC,
        "m200c_msun": "",
        "r200c_mpc": "",
        "n200c_equiv": "",
        "status": "no_200c_crossing_within_query_radius",
        "n200c_500_particle_flag": False,
    }
    if len(radii) > 1:
        enclosed_mass = (central + np.arange(1, len(radii) + 1, dtype=np.float64)) * particle_mass_msun
        mean_density = enclosed_mass / ((4.0 / 3.0) * math.pi * radii**3)
        crossing = np.flatnonzero(mean_density <= threshold_msun_mpc3)
        if len(crossing):
            j = int(crossing[0])
            if j > 0:
                log_r0, log_r1 = np.log(radii[j - 1:j + 1])
                log_d0, log_d1 = np.log(mean_density[j - 1:j + 1])
                fraction = (math.log(threshold_msun_mpc3) - log_d0) / (log_d1 - log_d0)
                r200 = float(math.exp(log_r0 + fraction * (log_r1 - log_r0)))
                m200 = float((4.0 / 3.0) * math.pi * threshold_msun_mpc3 * r200**3)
                n200 = m200 / particle_mass_msun
                row_out.update({
                    "m200c_msun": m200,
                    "r200c_mpc": r200,
                    "n200c_equiv": n200,
                    "status": "measured_but_provisional",
                    "n200c_500_particle_flag": bool(n200 >= 500 and count >= 500),
                })
    rows.append(row_out)

fields = [
    "group_id", "hop_particles", "hop_mass_msun", "center_x_box", "center_y_box",
    "center_z_box", "particles_within_query_radius", "query_radius_mpc", "m200c_msun",
    "r200c_mpc", "n200c_equiv", "status",
    "n200c_500_particle_flag",
]
with (out / "candidate_m200c.csv").open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

measured = [r for r in rows if r["status"] == "measured_but_provisional"]
resolved = [r for r in measured if r["n200c_500_particle_flag"]]
summary = {
    "status": "PROVISIONAL_Z0_LCDM_200C_SCREENING_CATALOGUE",
    "snapshot": str(snapshot),
    "aexp": aexp,
    "omega_m": omega_m,
    "h": h,
    "parent_h0_km_s_mpc": 100.0 * h,
    "box_mpc_h": box_mpc_h,
    "particle_count": n,
    "particle_mass_msun": particle_mass_msun,
    "rho_crit_msun_mpc3": rho_crit_msun_mpc3,
    "overdensity_definition": "M200c: mean enclosed density equals 200 times critical density at z=0",
    "center_definition": "periodic circular-mean center of HOP member particles",
    "mass_profile_particles": "all one-fluid particles within the query sphere, including particles not assigned to the HOP group",
    "hop_candidate_filter": {
        "minimum_hop_particles": MIN_HOP_PARTICLES,
        "hop_member_mass_msun": [MIN_HOP_MASS_MSUN, MAX_HOP_MASS_MSUN],
    },
    "query_radius_mpc": QUERY_RADIUS_MPC,
    "hop_groups_in_catalogue": len(catalog),
    "candidates_profiled": len(rows),
    "candidates_with_200c_crossing": len(measured),
    "candidates_with_at_least_500_equivalent_particles_inside_m200c": len(resolved),
    "scope": "The 100-member diagnostic is not eligible for tracing below both 500-particle cuts.",
}
if n == 512**3:
    import hashlib
    run = snapshot.parents[1]
    with (run/"ic/ic_particle_ids").open("rb") as stream:
        summary["id_source_sha256"] = hashlib.file_digest(stream,"sha256").hexdigest()
    if "init_part: idp set from genetIC ic_particle_ids" not in (run/"run.log").read_text():
        raise ValueError("Missing explicit ID provenance")
(out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
