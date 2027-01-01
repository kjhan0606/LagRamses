"""Measure how the G451 QUMOND exterior response changes from redshift 49 to 39."""

import argparse
import json
import os
from pathlib import Path

import numpy as np
from scipy.fft import set_workers

from g451_parent_ring_forces import RADII, solve_parent
from g451_ring_environment import SITES, load_parent


def recorded_frames(data):
    return {site: data["profiles"][data["selections"][site]] for site in SITES}


def stage_layouts(frames, previous_mesh, level, refinement):
    """Keep the same comoving footprint with a new centre on the parent grid."""
    layouts = {}
    for site in SITES:
        width = previous_mesh["sites"][site]["cutout_width_proper_kpc"] / previous_mesh["cell_proper_kpc"]
        cells_at_base = int(round(width / 2**refinement))
        if cells_at_base <= 0 or cells_at_base % 2 or not np.isclose(width, cells_at_base * 2**refinement):
            raise ValueError("The old source window no longer aligns on the common parent grid")
        centre = np.asarray(frames[site]["xyz_box"], dtype=float)
        start = np.rint(centre * 2**(level-refinement)).astype(int) - cells_at_base // 2
        layouts[site] = {"parent_start": start * 2**refinement, "parent_width": int(round(width))}
    return layouts


def compare_epochs(new, old, current_frames, earlier_frames, box_kpc):
    terms = ("full_qumond", "interior_qumond", "exterior_qumond", "qumond_nonadditive")
    report = {}
    for site in SITES:
        centre = np.asarray(current_frames[site]["xyz_box"])
        earlier_centre = np.asarray(earlier_frames[site]["xyz_box"])
        distance = float(np.linalg.norm((centre-earlier_centre+.5) % 1-.5) * box_kpc)
        directions = np.asarray([current_frames[site]["j_kpc_kms"], earlier_frames[site]["j_kpc_kms"]])
        axes = directions / np.linalg.norm(directions, axis=1)[:, None]
        tilt = float(np.degrees(np.arccos(np.clip(axes[0] @ axes[1], -1., 1.))))
        rings = []
        for previous, fixed, current in zip(old["sites"][site]["rings"], new["unsplit_sites"][f"old_{site}"],
                                            new["sites"][site]["rings"], strict=True):
            radius = previous["radius_proper_kpc"]
            if fixed["radius_proper_kpc"] != radius or current["radius_proper_kpc"] != radius:
                raise ValueError("The two epochs use different ring radii")
            initial = previous["inward_median_m_s2"]
            final = current["inward_median_m_s2"]
            at_old_frame = fixed["full_qumond_m_s2"]
            temporal = at_old_frame-initial["full_qumond"]
            frame_change = final["full_qumond"]-at_old_frame
            if not np.isclose(temporal + frame_change, final["full_qumond"]-initial["full_qumond"],
                              rtol=1.e-12, atol=1.e-26):
                raise ValueError("The change in the signed radial median does not close")
            rings.append(dict(radius_proper_kpc=radius,
                              parent_resolved_at_both=previous["parent_resolved"] and current["parent_resolved"],
                              native_resolved_at_both=previous["native_amr_resolved"] and current["native_amr_resolved"],
                              earlier_medians_m_s2={key: initial[key] for key in terms},
                              later_medians_m_s2={key: final[key] for key in terms},
                              evolution_in_old_frame_m_s2=temporal, frame_change_at_z39_m_s2=frame_change))
        report[site] = dict(centre_shift_proper_kpc_at_z39=distance, oriented_axis_change_deg=tilt, rings=rings)
    return report


def read(path):
    return json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("diagnosis", type=Path)
    parser.add_argument("earlier_frames", type=Path)
    parser.add_argument("earlier_result", type=Path)
    args = parser.parse_args()
    latest = read(args.diagnosis)["qumond"]
    state = latest["state"]
    prior = read(args.earlier_result)
    if (args.snapshot.resolve() != Path(latest["snapshot"]) or state["step"] != 779
            or not np.isclose(state["aexp"], .025, rtol=1.e-12, atol=0) or state["active_stars"] or prior["step"] != 621 or prior["active_stars"]):
        raise ValueError("Expected the two verified gas-only QUMOND epochs")
    past_frames = recorded_frames(read(args.earlier_frames)["centre_rings"]["q"])
    now_frames = recorded_frames(latest["frames"])
    for site in SITES:
        np.testing.assert_array_equal(past_frames[site]["xyz_box"], prior["meshes"]["256"]["sites"][site]["centre_box"])
    all_frames = dict(now_frames, **{f"old_{site}": frame for site, frame in past_frames.items()})
    meshes = {}
    with set_workers(int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))):
        for refinement, size in enumerate(("256", "512")):
            old_mesh = prior["meshes"][size]
            mass, level, box_kpc = load_parent(args.snapshot, state, refinement=refinement)
            if str(len(mass)) != size:
                raise ValueError("The two epochs use different parent grid sizes")
            gas_mass = float(mass.sum())
            layouts = stage_layouts(now_frames, old_mesh, level, refinement)
            result = solve_parent(args.snapshot, mass, box_kpc, all_frames, layouts, include_uniform=True)
            del mass
            result["parent_gas_mass_msun"] = gas_mass
            if refinement:
                coarse = meshes["256"]
                np.testing.assert_allclose(gas_mass, coarse["parent_gas_mass_msun"], rtol=1.e-10, atol=0)
                for site in SITES:
                    np.testing.assert_allclose(result["sites"][site]["cutout_gas_mass_msun"],
                                               coarse["sites"][site]["cutout_gas_mass_msun"], rtol=1.e-10, atol=0)
            result["epoch_comparison"] = compare_epochs(result, old_mesh, now_frames, past_frames, box_kpc)
            meshes[size] = result
    print(json.dumps(dict(snapshot=str(args.snapshot), step=state["step"], redshift=39,
                          reference_redshift=prior["redshift"], proper_radii_kpc=RADII.tolist(), meshes=meshes,
                          scope=("Fixed-source periodic forces before stellar birth. Both epochs use the same "
                                 "comoving footprint width. The full field is also measured at the previous "
                                 "comoving centre and axis, at the same proper radii. At z=39 the uniform "
                                 "exterior response uses the same mesh and interior source as the other solves.")),
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
