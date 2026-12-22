"""Read stars and the gas around the tagged hydrogen-density maximum at the first paired epoch."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_ring_forces import measure
from zoom_tag_spin import GasMoment


def chunks(f):
    for key in f["hydro"]:
        level = int(key.removeprefix("level_"))
        mesh = f["amr"][key]
        for start in range(0, len(mesh["xg_1"]), 32768):
            octs = slice(start, start + 32768)
            cells = slice(8*start, 8*(start+32768))
            yield level, mesh, f["hydro"][key], octs, cells


def positions(mesh, octs, ids, level):
    parent = grid_parent_coordinates(np.column_stack([mesh[f"xg_{i}"][octs] for i in (1,2,3)]), level)
    return (2*parent[ids//8]+CHILD_BITS[ids%8]+0.5)/2**level


def diagnostic(model, snapshot, summary):
    slot = 18 if model == "l" else 19
    with h5py.File(snapshot) as f:
        h = f["header"].attrs
        a, length, h0 = [float(np.asarray(h[k]).item()) for k in ("aexp","boxlen_ini","h0")]
        np.testing.assert_allclose(a, summary["aexp"], rtol=1.e-11, atol=0)
        units = physical_units(snapshot, a, length, h0)
        peak = -np.inf
        for level, mesh, gas, octs, cells in chunks(f):
            use = (mesh["son_flag"][cells] == 0) & (gas[f"uold_{slot}"][cells] > .5*gas["uold_1"][cells])
            ids = np.flatnonzero(use)
            if len(ids):
                hydrogen = gas["uold_7"][cells][ids]
                best = hydrogen.argmax()
                if hydrogen[best] > peak:
                    peak = hydrogen[best]
                    centre = positions(mesh, octs, ids[best:best+1], level)[0]
        if not np.isfinite(peak) or peak <= 0:
            raise ValueError("No tagged gas density maximum")
        moment = GasMoment()
        for level, mesh, gas, octs, cells in chunks(f):
            ids = np.flatnonzero(mesh["son_flag"][cells] == 0)
            pos = ((positions(mesh, octs, ids, level) - centre + .5) % 1 - .5)*units.box_kpc
            inside = np.linalg.norm(pos,axis=1) <= 2.
            if inside.any():
                near = ids[inside]
                rho = gas["uold_1"][cells][near]
                v = np.column_stack([gas[f"uold_{i}"][cells][near] for i in (2,3,4)])/rho[:,None]
                moment.add(rho*8.**-level,pos[inside],v*(units.box_kpc*M_PER_KPC/units.time_seconds/1000))
    result = {k:summary[k] for k in ("redshift","active_stars","cumulative_births","peak_tagged_hydrogen_cm3")}
    result.update(local_gas_cells=moment.count, aperture_proper_kpc=2., rings=[])
    amplitude = np.linalg.norm(moment.angular)
    if moment.count >= 3 and amplitude > 0:
        rings = measure(snapshot,[.25,.5,1.,2.,4.,8.],[0.],centre,moment.angular/amplitude,64,
                        ideal_gas_systemic_kms=moment.bulk)["rings"]
        for r in rings:
            result["rings"].append(dict(r_kpc=r["radius_physical_kpc"],vphi_kms=r["gas"]["mean_vphi_km_s"],
                vr_rms_kms=r["gas"]["rms_vr_km_s"],sigma_phi_kms=r["gas"]["variance_vphi_km2_s2"]**.5,
                vc_kms=r["force_equivalent_speed_km_s"],distinct_cells=r["distinct_leaf_cells"],
                centre_hits=r["azimuths_in_center_leaf"]))
    return result


if __name__ == "__main__":
    forecast = json.loads(Path(sys.argv[1]).read_text())
    report = {"sample":sys.argv[2],"models":{}}
    for model, i in (("q",3),("l",5)):
        snapshot, summary = map(Path,sys.argv[i:i+2])
        checked = json.loads(summary.read_text())
        assert forecast[model]["step"] == checked["step"]
        assert abs(forecast[model]["aexp"] - checked["aexp"]) < 1e-12
        row = diagnostic(model,snapshot,checked)
        row["timing_windows"] = forecast[model]["windows"]
        report["models"][model] = row
    print(json.dumps(report,indent=2,allow_nan=False))
