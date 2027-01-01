"""Test the dependence of G451 gas kinematics on the adopted centre."""
import json
from pathlib import Path

import h5py
import numpy as np

from g451_gas_report import chunks, positions
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_ring_forces import measure
from zoom_tag_spin import GasMoment


RADII = [.25, .5, 1., 2., 4., 8.]


class UnresolvedSpin(ValueError):
    """The gas aperture cannot define a spin axis."""


def aperture_moments(path, centres, model):
    moments = {key: GasMoment() for key in centres}
    with h5py.File(path) as handle:
        header = handle["header"].attrs
        args = [np.asarray(header[k]).item() for k in ("aexp", "boxlen_ini", "h0", "omega_m")]
        units = physical_units(path, *args)
        np.testing.assert_allclose([args[0], units.box_kpc], [model["aexp"], model["box_kpc"]],
                                   rtol=1.e-12, atol=0)
        assert model["step"] == header["nstep_coarse"].item()
        velocity_unit = units.box_kpc*M_PER_KPC/units.time_seconds/1000
        for level, mesh, gas, octs, cells in chunks(handle):
            ids = np.flatnonzero(mesh["son_flag"][cells] == 0)
            if not ids.size:
                continue
            xyz = positions(mesh, octs, ids, level)
            for centre, moment in moments.items():
                pos = ((xyz-centre+.5) % 1-.5)*units.box_kpc
                cut = np.linalg.norm(pos, axis=1) <= 2.
                if not cut.any():
                    continue
                near = ids[cut]
                rho = gas["uold_1"][cells][near]
                vel = np.column_stack([gas[f"uold_{i}"][cells][near] for i in (2,3,4)])/rho[:,None]
                moment.add(rho*8.**-level, pos[cut], vel*velocity_unit)
    return moments


def profile(path, centre, moment):
    if moment.count < 3:
        raise UnresolvedSpin("Fewer than three leaves in the gas aperture")
    j = moment.specific()
    norm = np.linalg.norm(j)
    if not np.isfinite(norm):
        raise ValueError("Nonfinite local spin")
    if norm <= 0:
        raise UnresolvedSpin("Unresolved local spin")
    rings = measure(path, RADII, [0.], np.array(centre), j/norm, 64,
                    ideal_gas_systemic_kms=moment.bulk)["rings"]
    records = []
    for r in rings:
        gas = r["gas"]
        records.append(dict(r_kpc=r["radius_physical_kpc"], vphi_kms=gas["mean_vphi_km_s"],
            vr_kms=gas["mean_vr_km_s"], vr_rms_kms=gas["rms_vr_km_s"],
            sigma_phi_kms=gas["variance_vphi_km2_s2"]**.5,
            distinct_cells=r["distinct_leaf_cells"], centre_hits=r["azimuths_in_center_leaf"],
            max_cell_kpc=r["cell_width_physical_min_median_max_kpc"][-1],
            inward_m_s2=r["inward_force_median_m_s2"],
            nonpositive_inward_samples=r["outward_or_zero_force_azimuths"]))
    if [r["r_kpc"] for r in records] != RADII:
        raise ValueError("Unexpected ring order")
    return dict(xyz_box=centre, local_gas_cells=moment.count, j_kpc_kms=j.tolist(),
                bulk_kms=moment.bulk.tolist(), rings=records)


def centred_profiles(path, branch, models, *, own_only=False, allow_unresolved=False):
    own = models[branch]
    keys = {k: tuple(own["peaks"][k]["xyz_box"]) for k in ("tag", "full", "intersection")}
    if not own_only:
        other = models["l" if branch == "q" else "q"]
        keys["partner_full"] = tuple(other["peaks"]["full"]["xyz_box"])
    # A peak shared by several selections defines just one measurement.
    by_location = {}
    for name, centre in keys.items():
        by_location.setdefault(centre, name)
    moments = aperture_moments(path, by_location, own)
    results = {}
    for centre, name in by_location.items():
        moment = moments[centre]
        try:
            results[name] = profile(path, centre, moment)
        except UnresolvedSpin as err:
            if not allow_unresolved:
                raise
            # A 2 kpc aperture can sample fewer than three cells at late
            # times. No ring or spin can be inferred in that frame.
            results[name] = dict(status="unresolved_spin", reason=str(err), xyz_box=centre,
                                 local_gas_cells=moment.count, j_kpc_kms=None, rings=[],
                                 bulk_kms=moment.bulk.tolist() if moment.count else None)
    return dict(selections={k:by_location[v] for k,v in keys.items()}, profiles=results)


def analyse(path, branch, models, prior):
    own = models[branch]
    assert own["births"] == prior["cumulative_births"] and own["active_stars"] == prior["active_stars"]
    measured = centred_profiles(path, branch, models)
    results = measured["profiles"]
    assert results["tag"]["local_gas_cells"] == prior["local_gas_cells"]
    for ring, old in zip(results["tag"]["rings"], prior["rings"], strict=True):
        for key in ("distinct_cells", "centre_hits", "r_kpc"):
            assert ring[key] == old[key]
        for key in ("vphi_kms", "sigma_phi_kms", "vr_rms_kms"):
            np.testing.assert_allclose(ring[key], old[key], rtol=1.e-11, atol=1.e-14)
    return measured


def main():
    data = json.loads(Path("region_history.json").read_text())
    results = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage, lp, qp = line.split()
        models = data[stage]["models"]
        prior = json.loads(Path(stage+"-report.json").read_text())
        assert prior["sample"] == stage
        results[stage] = {}
        for branch, path in (("l", lp), ("q", qp)):
            results[stage][branch] = analyse(Path(path), branch, models, prior["models"][branch])
            print(stage, branch, "reproduced previous centre", flush=True)
        for b, other in (("q","l"), ("l","q")):
            row = results[stage][b]
            cross = row["profiles"][row["selections"]["partner_full"]]["xyz_box"]
            np.testing.assert_array_equal(cross, models[other]["peaks"]["full"]["xyz_box"])
    assert list(results) == ["epoch", "resume", "extend"]
    with open("centre_rings.json", "x") as out:
        json.dump(results, out, allow_nan=False, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
