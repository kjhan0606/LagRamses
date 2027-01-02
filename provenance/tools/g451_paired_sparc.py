"""Compare the original G451 pair to the same SPARC curves at fixed g_bar.

Read the existing stellar analysis, including older observer revisions.
No snapshot access or Slurm submission. Run the science comparison on Grammar.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from g451_equal_acceleration import FINE, MODELS, interpolate
from g451_joint_rar import contrast, profile_statistics, projected_acceleration, segment_index
from g451_sky_rotation import RING_METHOD
from g451_sparc import INPUTS, context, model_offsets, read_points, samples_for, statistics
from g451_stellar_watch import check, review_inputs, verdict
from rar_zoom_matched_rar import G_DAGGER


def compare_view(pair, inc, reference):
    """Keep the same azimuth across each curve. Spin origins differ between models."""
    grid = reference["log_gbar"]
    tracks = [projected_acceleration(pair, inc, x) for x in grid]
    profiles = {m: profile_statistics([row[m] for row in tracks], reference["empirical_log_g"])
                for m in MODELS}
    points = [contrast(row) for row in tracks]
    # Differencing along a given sightline precedes taking the median.
    outer_inner = (profiles["q"]["outer_minus_inner_fine_median_dex"]
                   - profiles["l"]["outer_minus_inner_fine_median_dex"])
    offsets = {}
    for sample in ("strict", "common_ml05", "common_ml07"):
        values = offsets[sample] = model_offsets(profiles, reference[sample])
        if values is None:
            continue
        q, l = values["q"], values["l"]
        np.testing.assert_allclose(np.subtract(q["fine_dex"], l["fine_dex"]),
                                   [p["fine_median"] for p in points], rtol=0, atol=1e-12)
        np.testing.assert_allclose(q["outer_minus_inner_fine_dex"] - l["outer_minus_inner_fine_dex"],
                                   outer_inner, rtol=0, atol=1e-12)
    return dict(inclination_deg=inc, position_angles_deg={m: sorted(pair[m].projected[inc]) for m in MODELS},
                residuals=profiles, q_minus_l_dex=points, q_minus_l_outer_minus_inner_dex=outer_inner,
                model_minus_sparc_median=offsets)


def compare_interval(index, interval, samples):
    """Select one connected observed branch per galaxy over the exact intersection."""
    loc = interval["segments_proper_kpc"]
    pair = {m: index[m][tuple(loc[m])] for m in MODELS}
    check(all(np.all(np.diff(seg.log_gbar, axis=1) < 0) for seg in pair.values()),
          "non-declining baryonic acceleration")
    lo = 10.**max(s.bracket()[0] for s in pair.values())
    hi = min(G_DAGGER, 10.**min(s.bracket()[1] for s in pair.values()))
    check(0 < lo < hi and np.allclose([lo, hi], interval["gbar_bounds_m_s2"], rtol=1e-12, atol=0),
          "different common baryonic acceleration interval")
    inclinations = sorted(pair["q"].projected.keys() & pair["l"].projected.keys())
    check(inclinations and inclinations == interval["inclinations_deg"], "different matched inclinations")
    ref = context(samples, lo, hi)
    # Keep exactly the same observed galaxies and branch indices for both M/L values.
    high = {name: dict(log_obs=row["log_obs_ml07"]) for name, row in ref["paired_rows"].items()}
    ref["common_ml07"] = statistics(high, ref["empirical_log_g"])
    check(ref["common_ml07"]["galaxies"] == ref["common_ml05"]["galaxies"],
          "different paired mass-to-light samples")
    radii = {m: [float(10.**interpolate(np.log10(s.radii)[None, :], s.weights(x))[0, FINE])
                 for x in ref["log_gbar"]] for m, s in pair.items()}
    views = [compare_view(pair, inc, ref) for inc in inclinations]
    return dict(segments_proper_kpc=loc, fine_radii_proper_kpc=radii, gbar_bounds_m_s2=[lo, hi],
                reference=ref, views=views,
                status="covered" if ref["strict"]["galaxies"] else "no_continuous_observed_branch")


def compare(inputs, read_sky, read_sample):
    summary = verdict(*inputs)
    status = summary["projected_rar_status"]
    result = dict(stage=summary["stage"], pair=inputs[0]["pair"], writers=inputs[0]["writers"],
                  active_stars=summary["active_stars"], status=status,
                  fixed_radius_status=summary["fixed_radius_status"],
                  native_rar_status=summary["native_rar_status"], intervals=[])
    if status != "candidate":
        return result
    _, profile, contrasts, _ = inputs
    sky = read_sky()
    check(sky["radial_method"] == RING_METHOD, "wrong projected velocity estimator")
    index = segment_index(profile, sky)
    intervals = contrasts["equal_acceleration"]["outward_low_acceleration"]["intervals"]
    points, sources = read_sample()
    samples = samples_for(points)
    rows = [compare_interval(index, item, samples) for item in intervals]
    check(rows, "projected RAR without interval")
    result.update(aexp=profile["aexp"], intervals=rows, source_references=sources,
                  status="covered" if any(r["status"] == "covered" for r in rows)
                  else "no_continuous_observed_branch", sample_order="low to high gbar",
                  percentiles=[16, 50, 84], lcdm_resolution=summary["lcdm_resolution"],
                  local_context_only=True)
    return result


def run(analysis, watch, sparc):
    inputs, read = review_inputs(analysis, watch)
    result = compare(inputs, lambda: json.loads(read("projected_rotation.json")),
                     lambda: read_points(sparc))
    result["observer"] = watch
    if result["intervals"]:
        result["inputs_sha256"] = INPUTS
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path)
    parser.add_argument("watch", help="Completed G451 stellar observer job ID")
    parser.add_argument("sparc", type=Path, help="Directory with the three pinned SPARC tables")
    args = parser.parse_args()
    print(json.dumps(run(args.analysis, args.watch, args.sparc), indent=2, allow_nan=False))
