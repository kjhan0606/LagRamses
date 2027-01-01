"""Separate signed changes of ring medians at fixed position, radius and spin axis."""
import json
import math
import os
from pathlib import Path

import numpy as np
from scipy.fft import set_workers

from g451_parent_cdm import paired_fields
from g451_parent_ring_forces import RADII


def split(fields):
    """Start with the Newtonian total and remove CDM before varying either gas or force law."""
    total = fields["newtonian_gas_and_cdm"]
    nl, nq = fields["newtonian_lcdm_gas"], fields["newtonian_qumond_gas"]
    ql, qq = fields["qumond_lcdm_gas"], fields["qumond_qumond_gas"]
    if not all(math.isfinite(x) for x in (total, nl, nq, ql, qq)):
        raise ValueError("nonfinite radial acceleration")
    law = (ql - nl, qq - nq)
    gas = (nq - nl, qq - ql)
    terms = dict(remove_cdm=nl-total, change_law=sum(law)/2, change_gas=sum(gas)/2)
    gap = qq-total
    np.testing.assert_allclose([sum(terms.values()), nl-total+law[0]+gas[1],
                                nl-total+gas[0]+law[1]], gap, rtol=1.e-11, atol=1.e-26)
    return dict(terms=terms, difference=gap, law_at_l_gas=law[0], law_at_q_gas=law[1],
                gas_under_newton=gas[0], gas_under_qumond=gas[1],
                interaction=law[1]-law[0])


def resolved_rows(data):
    """Compare identical radii on the two meshes. Keep unresolved rings only in the raw table."""
    meshes = data["meshes"]
    rows = []
    for frame in ("l", "q"):
        pairs = [meshes[n]["frames"][frame] for n in ("256", "512")]
        for rings in pairs:
            np.testing.assert_array_equal([r["radius_proper_kpc"] for r in rings], RADII)
        for coarse, fine in zip(*pairs):
            radius = fine["radius_proper_kpc"]
            if not all(r["parent_resolved"] and r["native_amr_resolved"] for r in (coarse, fine)):
                continue
            a, b = [split(r["inward_median_m_s2"]) for r in (coarse, fine)]
            rows.append(dict(frame=frame, radius_proper_kpc=radius, coarse=a, fine=b,
                             changes={k: b["terms"][k]-v for k, v in a["terms"].items()}))
    if not rows:
        raise ValueError("no common resolved rings")
    return rows


def verify(paths, report, prior):
    state = report["models"]
    if (report["stage"], report["scope"], state["l"]["step"], state["q"]["step"],
        prior["step"], prior["snapshot"]) != ("z39", "pair", 1020, 779, 779, str(paths["q"])):
        raise ValueError("wrong G451 snapshots")
    np.testing.assert_array_equal(prior["proper_radii_kpc"], RADII)
    for m in ("l", "q"):
        if any(state[m][key] for key in ("births", "sinks", "active_stars")):
            raise ValueError("expected starless gas and no sinks")
        np.testing.assert_allclose(state[m]["aexp"], .025, rtol=1.e-12, atol=0)
        np.testing.assert_allclose(state[m]["box_kpc"], state["l"]["box_kpc"], rtol=1.e-12, atol=0)
    for n in ("256", "512"):
        ref = prior["meshes"][n]
        np.testing.assert_array_equal(ref["sites"]["tag"]["centre_box"],state["q"]["peaks"]["tag"]["xyz_box"])
        np.testing.assert_allclose(int(n)*ref["cell_proper_kpc"],state["q"]["box_kpc"],rtol=1.e-12,atol=0)
    return state


def read(name):
    return json.loads(Path(name).read_text())


def main():
    stage, l, q = Path("snapshots.txt").read_text().split()
    if stage != "z39":
        raise ValueError(stage)
    paths = dict(l=Path(l), q=Path(q))
    prior = read("evolution.json")
    state = verify(paths, read("report.json"), prior)
    centres = {m: state[m]["peaks"]["tag"]["xyz_box"] for m in paths}
    with set_workers(int(os.environ["SLURM_CPUS_PER_TASK"])):
        result = paired_fields(paths, state, read("measurements.json"), centres, 8, state["l"]["box_kpc"],
                               prior["meshes"]["256"]["parent_gas_mass_msun"], prior)
    for n, mesh in result["meshes"].items():
        residual = mesh["poisson_residuals"]
        errors = [residual["lcdm_newtonian_total"], *residual["lcdm_gas"].values(),
                  *residual["qumond_gas"].values()]
        if not all(0 <= e < 1.e-8 for e in errors):
            raise ValueError("large Poisson residual")
        reference = prior["meshes"][n]["sites"]["tag"]["rings"]
        np.testing.assert_allclose([r["inward_median_m_s2"]["newtonian_qumond_gas"]
                                    for r in mesh["frames"]["q"]],
                                   [r["inward_median_m_s2"]["full_newtonian"] for r in reference],
                                   rtol=1.e-10, atol=1.e-24)
    Path("fields.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    earlier = read("parent_cdm.json")
    if earlier["step"] != 621 or not 48.98 < earlier["redshift"] < 48.99:
        raise ValueError("wrong earlier epoch")
    print(json.dumps(dict(units="m/s^2, positive inward", step621=resolved_rows(earlier),
                          z39=resolved_rows(result)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
