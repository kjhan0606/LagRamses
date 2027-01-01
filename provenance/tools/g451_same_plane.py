"""Compare the two G451 force fields on the same physical circles at z=58.832."""
import csv
import json
import math
from pathlib import Path

import h5py
import numpy as np

from g451_force_clock_check import measure
from g451_force_points import plan
from ramses_snapshot_units import M_PER_KPC, expansion_kinematics, proper_radial_moments


def read(path):
    return json.loads(Path(path).read_text())


def check_state(path, model, report):
    with h5py.File(path) as handle:
        h = handle["header"].attrs
        a, h0, om, ol, ok = (h[k].item() for k in ("aexp", "h0", "omega_m", "omega_l", "omega_k"))
        assert h["nstep_coarse"].item() == report["step"]
        assert np.asarray(h.get("qumond_force_enabled", 0)).item() == int(model == "q")
        if model == "q":
            assert h["qumond_source_generation"].item() == report["step"]
        assert report["active_stars"] == report["sinks"] == 0
        assert math.isclose(a, report["aexp"], rel_tol=1e-13)
    return expansion_kinematics(a, h0, om, ol, ok)


def quantities(r, values, expansion):
    hubble, coefficient = expansion
    inward = values["inward_m_s2"]
    relative = inward + coefficient * r
    mean, rms = proper_radial_moments(values["vr_kms"], values["vr_rms_kms"], hubble * r)
    vphi, sigma = values["vphi_kms"], values["sigma_phi_kms"]
    return dict(peculiar_m_s2=inward, background_m_s2=coefficient*r, relative_m_s2=relative,
                peculiar_over_H2R=inward * M_PER_KPC / ((1000*hubble)**2 * r),
                equivalent_speed_kms=math.sqrt(relative*r*M_PER_KPC)/1000 if relative > 0 else None,
                vphi_kms=vphi, sigma_phi_kms=sigma, vr_proper_kms=mean, vr_rms_proper_kms=rms,
                streaming_dominates=bool(abs(vphi) > max(sigma, rms)),
                nonpositive_peculiar_samples=int(values["nonpositive_inward_samples"]))


def check_saved(values, reference):
    for field, value in values.items():
        tol = 1e-26 if field == "inward_m_s2" else 1e-12
        np.testing.assert_allclose(value, reference[field], rtol=1e-10, atol=tol)


def layout(frame, levels, index):
    center, *leaves = frame["index"]
    ring = leaves[64*index:64*(index+1)]
    assert len(ring) == 64
    return len(set(ring)), ring.count(center), min(levels[j] for j in ring)


def main():
    stage, left, right = Path("snapshots.txt").read_text().split()
    assert stage == "extend"
    models = read("report.json")["models"]
    clock = read("clock.json")
    assert clock["before_identical"] and clock["step"] == models["l"]["step"] == 572
    assert models["q"]["step"] == 480
    data = read("measurements.json")
    expansion = {}
    for model, snapshot in zip("lq", (left, right)):
        m = models[model]
        np.testing.assert_allclose([m["aexp"], m["box_kpc"]],
                                   [clock["aexp"], models["l"]["box_kpc"]], rtol=1e-13)
        expansion[model] = check_state(snapshot, model, m)
        np.testing.assert_allclose(expansion[model][0], data["spheres"][model]["H_kms_per_kpc"], rtol=1e-12)

    def profile(model, label):
        record = data["centre_rings"][model]
        return record["profiles"][record["selections"][label]]

    # Keep each model's bulk velocity in its own two-kpc aperture. Rotate
    # only the QUMOND sampling plane, keeping the signed Lambda CDM normal.
    frames = {}
    selections = {}
    for peak in "lq":
        l = profile("l", "full" if peak == "l" else "partner_full")
        q = profile("q", "full" if peak == "q" else "partner_full")
        assert l["xyz_box"] == q["xyz_box"] == models[peak]["peaks"]["full"]["xyz_box"]
        assert [x["r_kpc"] for x in l["rings"]] == [x["r_kpc"] for x in q["rings"]] == [.25, .5, 1., 2., 4., 8.]
        frames[peak+"_native"] = q
        frames[peak+"_common"] = dict(q, j_kpc_kms=l["j_kpc_kms"])
        selections[peak] = l, q
    qpath = Path(right)
    plan(qpath, frames, model="q", native=read(qpath.parents[1]/"summary.json"), ranks=16)
    meta = read("geometry.json")
    original_geometry = read("lcdm_geometry.json")
    assert original_geometry["step"] == clock["step"]
    assert original_geometry["azimuths"] == meta["azimuths"]
    assert original_geometry["box_kpc"] == meta["box_kpc"]
    levels = [int(row.split()[0]) for row in Path("clock_cells.txt").read_text().splitlines()[1:]]
    sample = np.load("checkpoint_sample.npy", allow_pickle=False)
    assert len(sample) == len(levels) and meta["azimuths"] == 64
    with open("rings8.csv") as stream:
        replay = list(csv.DictReader(stream))
    assert len(replay) == 12
    results = {}
    for peak, (l, q) in selections.items():
        axis_l, axis_q = (np.asarray(p["j_kpc_kms"]) for p in (l, q))
        cosine = axis_l @ axis_q / (np.linalg.norm(axis_l)*np.linalg.norm(axis_q))
        result = results[peak] = dict(centre_box=l["xyz_box"],
            directed_axis_angle_deg=math.degrees(math.acos(np.clip(cosine, -1., 1.))), rings=[])
        native, common = (meta["frames"][peak+suffix] for suffix in ("_native", "_common"))
        old, aligned = (measure(sample, frame, meta) for frame in (native, common))
        label = "tag" if peak == "l" else "partner_full"
        frame = original_geometry["frames"][label]
        assert {key: frame[key] for key in l} == l
        assert frame["j_kpc_kms"] == common["j_kpc_kms"] and frame["xyz_box"] == common["xyz_box"]
        for i, reference in enumerate(l["rings"]):
            r = reference["r_kpc"]
            row, = [item for item in replay if item["frame"] == label and float(item["proper_kpc"]) == r]
            assert int(row["distinct_cells"]) == reference["distinct_cells"]
            assert int(row["central_hits"]) == reference["centre_hits"]
            assert float(row["cell_kpc"]) == reference["max_cell_kpc"]
            saved, refreshed = ({k: float(row[prefix+k]) for k in old} for prefix in ("saved_", "refreshed_"))
            check_saved(saved, reference)
            original = {k: v[i] for k, v in old.items()}
            check_saved(original, q["rings"][i])
            assert layout(native, levels, i)[:2] == (q["rings"][i]["distinct_cells"], q["rings"][i]["centre_hits"])
            rotated = {k: v[i] for k, v in aligned.items()}
            cells, hits, level = layout(common, levels, i)
            width = meta["box_kpc"] / 2**level
            good = hits == int(row["central_hits"]) == 0 and r >= 2*max(width, float(row["cell_kpc"]))
            l0, l1 = (quantities(r, x, expansion["l"]) for x in (saved, refreshed))
            q0, q1 = (quantities(r, x, expansion["q"]) for x in (original, rotated))
            result["rings"].append(dict(radius_kpc=r, passes_two_cell_cut=good,
                l_cells=int(row["distinct_cells"]), q_cells=cells, q_centre_hits=hits,
                l_width_kpc=float(row["cell_kpc"]), q_width_kpc=width,
                lcdm_saved=l0, lcdm_refreshed=l1, qumond_own_plane=q0, qumond_common_plane=q1,
                lcdm_refresh_m_s2=l1["peculiar_m_s2"]-l0["peculiar_m_s2"],
                qumond_plane_shift_m_s2=q1["peculiar_m_s2"]-q0["peculiar_m_s2"],
                lcdm_minus_qumond_peculiar_m_s2=l1["peculiar_m_s2"]-q1["peculiar_m_s2"],
                lcdm_minus_qumond_relative_m_s2=l1["relative_m_s2"]-q1["relative_m_s2"]))
    return dict(aexp=clock["aexp"], redshift=1/clock["aexp"]-1, expansion=expansion,
                scope="Equal scale factor and physical circles at each full-coverage peak. "
                      "The gas defines the axes. No stars or circular orbits are assumed.", peaks=results)


if __name__ == "__main__":
    assert __debug__
    print(json.dumps(main(), indent=2, allow_nan=False))
