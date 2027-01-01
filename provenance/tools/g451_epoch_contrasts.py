"""Separate fixed-radius rotation slopes from RAR comparisons in the G451 L12 search."""
import argparse
import json
from pathlib import Path

from g451_equal_acceleration import compare as equal_acceleration
from g451_rotation_shape import compare as rotation_shape
from rar_zoom_matched_rar import streaming_radii_by_model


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
    if status == "failed":
        # A failure of the gas projection is not evidence for a lack of RAR overlap.
        rar = dict(stage=stage, status="projection_failed", comparisons=[],
                   diagnostic=sky["diagnostic"])
    else:
        rar = equal_acceleration(native, sky)
    return dict(stage=stage, aexp=native["aexp"], projection_status=status,
                stars={m: native["models"][m]["stars"] for m in "lq"},
                rotation_shape=shape, equal_acceleration=rar,
                scope=("The slope comparison fixes proper radius. The RAR comparison fixes baryonic "
                       "acceleration and permits different radii. Neither establishes stellar spin "
                       "stability, particle resolution or convergence between zoom levels."))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("projected", type=Path)
    args = parser.parse_args()
    report = contrasts(json.loads(args.native.read_text()), json.loads(args.projected.read_text()))
    print(json.dumps(report, indent=2, allow_nan=False))
