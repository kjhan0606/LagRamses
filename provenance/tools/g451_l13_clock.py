"""Measure the clock of the saved Lambda CDM force in a verified G451 gas frame."""
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

from g451_force_clock_check import collect, rings, verify
from g451_force_points import plan
from rar_zoom_ring_forces import measure


def read(path):
    return json.loads(Path(path).read_text())


def prepare(snapshot, report, ranks):
    snapshot = Path(snapshot).resolve()
    branch = read(report)['models']['l']
    if branch['checkpoint'] != str(snapshot):
        raise ValueError('The gas report refers to a different Lambda CDM snapshot')
    streaming = branch['gas_streaming']
    if streaming['status'] != 'measured':
        return dict(status=streaming['status'], reason=streaming['reason'])
    summary = read(snapshot.parents[1] / 'summary.json')
    frames = {'tag': streaming['profiles'][streaming['selections']['tag']]}
    plan(snapshot, frames, native=summary, ranks=ranks)
    return dict(status='prepared', rank_count=ranks, step=summary['step'], aexp=summary['aexp'])


def prepare_stellar(snapshot, report, ranks):
    """Reproduce the accepted RAR annuli in the saved Lambda CDM state."""
    snapshot = Path(snapshot).resolve()
    rar = read(report)
    branch = rar["models"]["l"]
    if branch["snapshot"] != str(snapshot):
        raise ValueError("The stellar RAR used a different Lambda CDM snapshot")
    selected = branch.get("selected")
    if branch["status"] != "stellar_frame" or not selected:
        raise ValueError("A stellar association must pass the G451 selection")
    summary = read(snapshot.parents[1] / "summary.json")
    group = branch["group"]
    if (selected["first_star_id"] != group["first_star_id"] or selected["centre_box"] != group["centre_box"]
            or summary["active_stars"] < group["stars"]
            or not math.isclose(rar["aexp"], summary["aexp"], rel_tol=1e-11)):
        raise ValueError("The stellar RAR and checkpoint census do not match")
    accepted = [ring for ring in branch["rings"] if not ring["flags"]]
    if len(accepted) < 2:
        raise ValueError("Expected at least two accepted stellar-frame annuli")
    normal = group["kinematics"]["spin_axis"]
    bulk = group["kinematics"]["bulk_velocity_kms"]
    centre = group["centre_box"]
    measured = measure(snapshot, [r["radius_kpc"] for r in branch["rings"]], [0.], centre, normal, 64,
                       ideal_gas_systemic_kms=bulk)
    rows = {row["radius_physical_kpc"]: row for row in measured["rings"]}
    rings_reference = []
    for signed in accepted:
        radius = signed["radius_kpc"]
        row, gas = rows[radius], rows[radius]["gas"]
        np.testing.assert_allclose(
            [row["inward_force_median_m_s2"], gas["mean_vphi_km_s"], gas["rms_vr_km_s"]],
            [signed["g_grav"], signed["vphi_kms"], signed["vr_rms_peculiar_kms"]], rtol=1e-12, atol=0.)
        if row["distinct_leaf_cells"] != signed["native_leaves"]:
            raise ValueError("The stellar replay used different AMR leaf samples")
        rings_reference.append(dict(r_kpc=radius, inward_m_s2=row["inward_force_median_m_s2"],
            vphi_kms=gas["mean_vphi_km_s"], vr_kms=gas["mean_vr_km_s"], vr_rms_kms=gas["rms_vr_km_s"],
            sigma_phi_kms=math.sqrt(gas["variance_vphi_km2_s2"]), distinct_cells=row["distinct_leaf_cells"],
            centre_hits=row["azimuths_in_center_leaf"], max_cell_kpc=row["cell_width_physical_min_median_max_kpc"][-1],
            nonpositive_inward_samples=row["outward_or_zero_force_azimuths"]))
    frames = {"stellar": dict(xyz_box=centre, spin_axis=normal, bulk_kms=bulk, rings=rings_reference,
                              hubble_kms_per_kpc=branch["hubble_kms_per_kpc"])}
    plan(snapshot, frames, native=summary, ranks=ranks)
    return dict(status="prepared", rank_count=ranks, step=summary["step"], aexp=summary["aexp"],
                first_star_id=group["first_star_id"], accepted_proper_kpc=[row["r_kpc"] for row in rings_reference])


def compare(root, ranks):
    root = Path(root)
    meta = read(root / 'geometry.json')
    before, after, dt, _ = collect(root, meta, ranks)
    reference = np.load(root / 'checkpoint_sample.npy', allow_pickle=False)
    stellar = 'stellar' in meta['frames']
    checks = verify(reference, before, after, dt, measure_pre_refresh_changes=stellar)
    measured = list(rings(meta, before, after, checkpoint=reference if stellar else None))
    with open(root / 'rings.csv', 'x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(measured[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(measured)
    resolved = [row for row in measured if row['delta_g_dex'] is not None
                and row['central_hits'] == 0 and row['proper_kpc'] >= 2 * row['cell_kpc']]
    scope = ('Accelerations and gas velocities in accepted stellar-frame annuli through the native '
             'restart sequence.' if stellar else
             'Instantaneous accelerations and gas velocities at the tagged gas peak.')
    return dict(step=meta['step'], aexp=meta['a'], redshift=1 / meta['a'] - 1, checks=checks,
                resolved_proper_kpc=[row['proper_kpc'] for row in resolved],
                max_abs_force_offset_dex=max((abs(row['delta_g_dex']) for row in resolved), default=None),
                max_abs_equivalent_speed_offset_kms=max((abs(row['refreshed_vc_kms'] - row['saved_vc_kms'])
                                                         for row in resolved), default=None),
                max_abs_streaming_speed_offset_kms=max((abs(row['delta_vphi_kms'])
                                                        for row in resolved), default=None),
                scope=scope)


if __name__ == '__main__':
    mode, *args = sys.argv[1:]
    if mode in ('prepare', 'prepare-stellar'):
        snapshot, report, ranks = args
        function = prepare if mode == 'prepare' else prepare_stellar
        result = function(snapshot, report, int(ranks))
    elif mode == 'compare':
        root, ranks = args
        result = compare(root, int(ranks))
    else:
        raise ValueError(f'Unknown mode {mode}')
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda value: value.item()))
