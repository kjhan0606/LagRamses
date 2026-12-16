"""Localize density differences and decompose their common Poisson force."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import distance_transform_edt

from fdm_amr_interface import LEVEL, N, fields, regions
from fdm_timestep_convergence import poisson_force


def squared_norm(array):
    return float(np.vdot(array, array).real)


def density_localization(delta, refined):
    """Use the same physical sided distances at both native resolutions."""
    distance = np.where(refined, distance_transform_edt(refined), distance_transform_edt(~refined))
    total = squared_norm(delta)
    profile = {}
    for side, selected in (("fine", refined), ("coarse", ~refined)):
        lower = 0
        for upper in (2, 4, 8, np.inf):
            mask = selected & (distance > lower) & (distance <= upper)
            key = f"{side}_{lower}_to_{upper}"
            part = squared_norm(delta[mask])
            profile[key] = dict(cells=int(mask.sum()),
                                volume_fraction=float(mask.mean()),
                                squared_density_fraction=part/total if total > 0 else None,
                                density_rms_code=float(np.sqrt(part/mask.sum())))
            lower = upper
    if total > 0:
        np.testing.assert_allclose(sum(x["squared_density_fraction"] for x in profile.values()), 1.,
                                   rtol=1.e-12, atol=0)
    return profile


def decompose_force(density, header, masks):
    """Apply Poisson to each density region and measure its signed force projection."""
    full = poisson_force(density, header)
    pieces = {name: poisson_force(np.where(mask, density, 0.), header) for name, mask in masks.items()}
    closure = np.linalg.norm(sum(pieces.values()) - full)
    if closure > 1.e-11*np.linalg.norm(full):
        raise ValueError("Regional Poisson reconstructions do not sum to the full force")
    result = {}
    for name, mask in masks.items():
        vector = full[:, mask]
        energy = squared_norm(vector)
        projections = {region: float(np.vdot(vector, force[:, mask]).real)/energy
                       for region, force in pieces.items()}
        np.testing.assert_allclose(sum(projections.values()), 1., rtol=1.e-11, atol=0)
        result[name] = dict(force_rms_code=float(np.sqrt(energy/mask.sum())),
                            source_projection_fraction=projections)
    return result


def density_difference(root, hybrid, wave, fine_level, frame, endpoint):
    difference = []
    for index in (1, 2):
        rel = f"output_{index:05d}/data_{index:05d}.h5"
        h_header, h_rho, h_mask, h_steps = fields(root / hybrid / rel, hybrid, fine_level=fine_level)
        w_header, w_rho, w_mask, w_steps = fields(root / wave / rel, wave, fine_level=fine_level)
        np.testing.assert_allclose(list(h_header.values()), list(w_header.values()), rtol=1.e-11)
        np.testing.assert_array_equal(h_mask, w_mask)
        if h_steps != w_steps or h_steps != (0 if index == 1 else frame["parent_steps"]):
            raise ValueError("Mismatched snapshot step")
        np.testing.assert_allclose(h_header["aexp"], float(np.float32(.01)) if index == 1 else endpoint,
                                   rtol=1.e-11, atol=0)
        difference.append((h_header, h_rho-w_rho, h_mask))
    initial, final = difference
    np.testing.assert_array_equal(initial[2], final[2])
    return initial[:2], final[:2], initial[2]


def analysis(root, endpoint):
    archived = json.loads((root / "controls.json").read_text())
    if not archived["common_parent_steps"] or archived["endpoint"] != endpoint:
        raise ValueError("Expected the verified common-clock reference")
    report = {}
    pairs = (("hjm_sync64", "wave64", 7, "synchronous_solver64"),
             ("hjm_sub128", "wave128", 8, "combined_solver128"))
    for hybrid, wave, fine_level, key in pairs:
        original = archived["comparisons"]["full"][key]
        (head0, rho0), (head1, rho1), refined = density_difference(
            root, hybrid, wave, fine_level, archived["histories"][wave], endpoint)
        masks = regions(refined)
        evolved = rho1 - (head0["aexp"]/head1["aexp"])*rho0
        initial = decompose_force(rho0.sum(axis=0), head0, masks)
        final = decompose_force(rho1.sum(axis=0), head1, masks)
        change = decompose_force(evolved.sum(axis=0), head1, masks)
        for region in masks:
            for calculated, kind in ((final, "final_force"), (change, "force_change")):
                np.testing.assert_allclose(calculated[region]["force_rms_code"],
                                           original[kind][region]["delta_rms_code"],
                                           atol=1.e-26, rtol=1.e-8)
            reference = original["final_force"][region]["reference_rms_code"]
            for frame in (initial, final, change):
                frame[region]["force_rms_over_finest_final"] = frame[region]["force_rms_code"]/reference
        report[key] = dict(
            initial_force=initial, final_force=final, evolved_force=change,
            density_profiles={
                name: {species: density_localization(delta[i], refined)
                       for i, species in enumerate(("gas", "fdm"))}
                for name, delta in (("initial", rho0), ("final", rho1), ("evolved_source", evolved))
            },
        )
    return dict(endpoint=endpoint, report_level=LEVEL, report_mesh=N, comparisons=report)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("endpoint", type=float)
    args = cli.parse_args()
    print(json.dumps(analysis(args.root, args.endpoint), indent=2, allow_nan=False))
