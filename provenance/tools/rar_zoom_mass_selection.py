"""Screen photometric zoom mass budgets against the registered 25 Mpc/h parent catalogue."""

import argparse
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np

from lcdm_z0_candidate_lagrangian_trace import convert_200c_profile
from ngc2403_cpu512_radial_holdout import sha256
from ngc2403_external_halo import halo_parameters, write_table


RESULTS = Path(__file__).resolve().parents[1] / "results"
TRACE = RESULTS / "lcdm_photometric_zoom_1578501"


def read_json(path):
    return json.loads(path.read_text())


def read_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def photometry():
    path = RESULTS / "ngc2403_external_halo_1324385/halo.csv"
    h, = [a for a in read_rows(path) if float(a["distance_mpc"]) == 3.16 and
          float(a["stellar_offset_dex"]) == float(a["c_offset_dex"]) == 0]
    return {
        "NGC2403": {"kroupa_converted": float(h["mstar_chabrier_msun"])},
        "NGC7793": read_json(RESULTS / "ngc7793_photometric_halo_20261203/summary.json")["stellar_mass_anchors_chabrier_msun"],
        "DDO154": read_json(RESULTS / "ddo154_photometric_halo_20261203/summary.json")["stellar_mass_anchors_msun"],
        "DDO52": read_json(RESULTS / "ddo52_stellar_source_20261203/summary.json")["mass_Msun_ML05"],
    }


def screen(parent_dir, hop_dir, output):
    registered = {Path(p).name: h for h, p in (s.split() for s in (TRACE / "parent_inputs.sha256").read_text().splitlines())}
    paths = [parent_dir / "summary.json", parent_dir / "candidate_m200c.csv", hop_dir / "catalog.csv"]
    hashes = {p.name: sha256(p) for p in paths}
    if any(d != registered[n] for n, d in hashes.items()):
        raise ValueError("Parent product differs from registered Group 434 input")
    parent = read_json(paths[0])
    particle = parent["particle_mass_msun"]
    count_min = parent["hop_candidate_filter"]["minimum_hop_particles"]
    measured = [r for r in read_rows(paths[1]) if r["status"] == "measured_but_provisional" and
                r["n200c_500_particle_flag"].lower() == "true"]
    halo_mass = np.array([float(r["m200c_msun"]) for r in measured])
    gids = np.array([int(r["group_id"]) for r in measured])
    if len(gids) != parent["candidates_with_at_least_500_equivalent_particles_inside_m200c"] or len(set(gids)) != len(gids):
        raise ValueError("Unexpected parent candidate inventory")
    hops = read_rows(paths[2])
    hop = {int(r["group_id"]): r for r in hops}
    hop_ids = np.array([int(r["group_id"]) for r in hops])
    hop_n = np.array([int(r["particle_count"]) for r in hops])
    hop_mass = np.array([float(r["hop_mass_msun"]) for r in hops])
    positions = np.array([[float(r[k]) for k in ("x_box", "y_box", "z_box")] for r in hops])
    box_kpc = parent["box_mpc_h"] / parent["h"] * 1000
    parent_ref = read_json(TRACE / "summary.json")["reference"]
    budget, nominees, joint = [], [], []
    for galaxy, anchors in photometry().items():
        targets = []
        intersection = np.ones(len(gids), dtype=bool)
        for label, star_mass in anchors.items():
            scenarios = []
            for ds, dc in product((-.15, 0., .15), (-.11, 0., .11)):
                mass, radius, c = halo_parameters(star_mass, ds, dc)
                match, parent_radius = convert_200c_profile(mass, radius, c, parent["parent_h0_km_s_mpc"])
                count = match / particle
                entry = dict(galaxy=galaxy, anchor=label, stellar_mass_msun=star_mass, stellar_offset_dex=ds,
                             concentration_offset_dex=dc, original_m200c_msun=mass, parent_m200c_msun=match,
                             parent_r200c_kpc=parent_radius, expected_parent_dmo_particles=count,
                             expected_512_parent_particles=count*8, expected_l12_cdm_count=count*8**4,
                             expected_l13_cdm_count=count*8**5)
                scenarios.append(entry)
                if ds == dc == 0:
                    nominal = entry
            low, high = min(a["parent_m200c_msun"] for a in scenarios), max(a["parent_m200c_msun"] for a in scenarios)
            available = (halo_mass >= low) & (halo_mass <= high)
            targets.append(nominal["parent_m200c_msun"])
            intersection &= available
            for a in scenarios:
                a["eligible_parent_haloes_in_anchor_mass_envelope"] = np.count_nonzero(available)
            budget.extend(scenarios)
            if galaxy == "NGC2403":
                np.testing.assert_allclose(nominal["parent_m200c_msun"], parent_ref["comparison_m200c_msun"], rtol=1e-12)
            # Do not substitute the catalogue's low-mass edge for an unresolved anchor.
            if nominal["expected_parent_dmo_particles"] < count_min:
                continue
            for rank, i in enumerate(sorted(np.flatnonzero(available),
                    key=lambda i: (abs(np.log10(halo_mass[i]/nominal["parent_m200c_msun"])), gids[i]))[:12], 1):
                gid = int(gids[i])
                row = hop[gid]
                centre = [float(row[k]) for k in ("x_box", "y_box", "z_box")]
                use = (hop_ids != gid) & (hop_n >= count_min) & (hop_mass >= .5*float(row["hop_mass_msun"]))
                delta = positions[use] - centre
                distances = np.linalg.norm(delta-np.rint(delta), axis=1) * box_kpc
                near = np.argmin(distances)
                nr = distances[near]/(1000*float(measured[i]["r200c_mpc"]))
                nominees.append(dict(galaxy=galaxy, anchor=label, mass_rank=rank, group_id=gid,
                    m200c_msun=halo_mass[i], n200c_equiv=measured[i]["n200c_equiv"],
                    nearest_listed_neighbor=int(hop_ids[use][near]), neighbor_distance_r200c=nr,
                    passes_neighbor_distance=bool(nr > 3)))
        # Multiple photometric reductions of a galaxy describe a single target.
        # Minimax log-mass distance gives equal importance to the extreme anchors.
        if np.any(intersection):
            score = np.max(np.abs(np.log10(halo_mass[:,None] / targets)), axis=1)
            ranked = sorted(np.flatnonzero(intersection), key=lambda i: (score[i], gids[i]))
            for rank, i in enumerate(ranked[:12], 1):
                joint.append(dict(galaxy=galaxy, rank=rank, group_id=gids[i], parent_m200c_msun=halo_mass[i],
                    min_nominal_target_msun=min(targets), max_nominal_target_msun=max(targets),
                    max_nominal_offset_dex=score[i], groups_in_all_anchor_envelopes=len(ranked),
                    min_envelope_match_msun=halo_mass[ranked].min(), max_envelope_match_msun=halo_mass[ranked].max()))
    output.mkdir()
    write_table(output/"photometric_mass_budget.csv", budget)
    write_table(output/"parent_shortlist.csv", nominees)
    write_table(output/"shared_anchor_shortlist.csv", joint)
    info = dict(input_sha256=hashes, parent_particles=parent["particle_count"],
                parent_particle_mass_msun=particle, eligible_m200c_min_msun=float(halo_mass.min()),
                eligible_m200c_max_msun=float(halo_mass.max()), eligible_groups=len(gids),
                l12_million_particle_total_mass_msun=particle*1e6 / 8**4)
    (output/"parent.json").write_text(json.dumps(info, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("so_directory", type=Path)
    parser.add_argument("hop_directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    screen(args.so_directory, args.hop_directory, args.output)
