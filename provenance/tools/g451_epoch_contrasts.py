"""Separate fixed-radius rotation slopes from RAR comparisons in the G451 L12 search."""
import argparse
import json
import math
from pathlib import Path

from g451_equal_acceleration import compare as equal_acceleration
from g451_rotation_shape import compare as rotation_shape
from rar_zoom_matched_rar import streaming_radii_by_model


def acceleration_coverage(intervals):
    """Count each acceleration once, even for a non-monotone profile."""
    merged = []
    for lo, hi in sorted(row["gbar_bounds_m_s2"] for row in intervals):
        if not (0 < lo < hi and math.isfinite(hi)):
            raise ValueError("Invalid baryonic acceleration interval")
        if merged and lo <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return dict(bounds_m_s2=merged, width_dex=math.fsum(math.log10(hi/lo) for lo, hi in merged))


def contrasts(native, sky):
    """Describe available measurements without deciding to stop the integration."""
    stage = native["stage"]
    status = sky["status"]
    if sky.get("stage", stage if status == "failed" else None) != stage:
        raise ValueError("Projection and native stage disagree")
    support = streaming_radii_by_model(native)
    for m in "lq":
        model = native["models"][m]
        if support[m] and (model["status"] != "stellar_frame" or model["stars"] <= 0):
            raise ValueError("Streaming radii without a stellar frame")
    expected = "evaluated" if all(support.values()) else "no_common_stellar_streaming"
    if status not in (expected, "failed"):
        raise ValueError("Projection status disagrees with native support")

    shape = rotation_shape(native, sky if status == "evaluated" else None)
    failed = status == "failed"
    measurement = equal_acceleration(native, None if failed else sky)
    low = measurement["outward_low_acceleration"]
    coverage = dict(reference_gbar_m_s2=low["reference_gbar_m_s2"],
                    native=acceleration_coverage(low["native_intervals"]),
                    projected=None if failed else [
                        dict(inclination_deg=inc, **acceleration_coverage(
                            row for row in low["intervals"] if inc in row["inclinations_deg"]))
                        for inc in low["common_projected_inclinations_deg"]])
    # Preserve the projected failure signal for readers of the earlier format.
    rar = measurement
    if failed:
        rar = dict(stage=stage, status="projection_failed", comparisons=[],
                   diagnostic=sky["diagnostic"], intrinsic_only=measurement)
    return dict(stage=stage, aexp=native["aexp"], projection_status=status,
                stars={m: native["models"][m]["stars"] for m in "lq"},
                rotation_shape=shape, equal_acceleration=rar,
                outward_low_acceleration_coverage=coverage,
                scope=("The slope comparison fixes proper radius. The RAR comparison fixes baryonic "
                       "acceleration and permits different radii. Coverage counts the union of declining "
                       "branches below the reference scale separately for intrinsic rotation and each "
                       "inclination. A union can span multiple radial segments and viewing azimuths. "
                       "Neither comparison establishes stellar spin "
                       "stability, particle resolution or convergence between zoom levels."))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("projected", type=Path)
    args = parser.parse_args()
    report = contrasts(json.loads(args.native.read_text()), json.loads(args.projected.read_text()))
    print(json.dumps(report, indent=2, allow_nan=False))
