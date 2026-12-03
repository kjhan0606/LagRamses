"""Measure the DDO 154 feature sensitivity to the published THINGS inclination."""

import argparse
import hashlib
import io
import json
from pathlib import Path
import re
from tarfile import open as open_tar

import numpy as np
from PIL import Image

from ddo154_feature_uncertainty import interpolation_weights
from ddo154_hi_force import KPC_PER_ARCSEC, iorio_profile
from ddo154_things_feature import digitize_things
from ngc2403_cpu512_radial_holdout import sha256
from ngc2403_radial_contrast import contrast_weights


PANEL_SHA256 = "57731ce510443854b5b484228cd876bbf766c8a9f12a4457a93fadd190aa0122"
RADIUS_TICKS = np.polyfit([307, 356, 404, 453, 502], [0, 100, 200, 300, 400], 1)
INCLINATION_TICKS = np.polyfit([568, 589, 611], [80, 60, 40], 1)
IORIO_INCLINATION = 67.9

# A guide read from the thick black line. Search around the guide for the
# actual ink to distinguish the adopted geometry from the separate fits.
INCLINATION_GUIDE = [
    (345, 583.5), (356, 584), (362, 583.8), (371, 581.8), (380, 579.9), (388, 578.9),
    (398, 578.4), (405, 579.4), (414, 579.8), (424, 580.4), (432, 581.5), (440, 582.5),
    (453, 583.6), (464, 584.8), (474, 585.8), (485, 587.1), (494, 588.3), (501, 589),
]


def load_panel(archive):
    with open_tar(archive, "r:*") as tar:
        with tar.extractfile("figuur81.ps") as stream:
            source = stream.read()
    if hashlib.sha256(source).hexdigest() != PANEL_SHA256:
        raise ValueError("Unexpected version of the DDO 154 summary panel")
    match = re.search(rb"\n(FFD8[0-9A-F\r\n]*FFD9)>", source)
    if match is None:
        raise ValueError("Could not locate the original JPEG in Figure 81")
    with Image.open(io.BytesIO(bytes.fromhex(match[1].decode("ascii")))) as image:
        pixels = np.asarray(image.convert("L"))
    if pixels.shape != (756, 561):
        raise ValueError("Unexpected DDO 154 panel dimensions")
    return pixels


def trace_inclination(pixels):
    guide_x, guide_y = np.asarray(INCLINATION_GUIDE).T
    x = np.arange(int(guide_x[0]), int(guide_x[-1]) + 1)
    y = np.arange(576, 592)
    darkest = np.clip(130. - pixels[np.ix_(y, x)], 0, None)
    near_guide = np.abs(y[:, None] - np.interp(x, guide_x, guide_y)) <= 1.6
    ink = darkest * near_guide
    support = ink.sum(axis=0) > 0
    if not (support[0] and support[-1]) or support.mean() < 0.95:
        raise ValueError("The guide does not match the ink in the adopted inclination curve")
    line_y = np.interp(x, x[support], (y @ ink[:, support]) / ink[:, support].sum(axis=0))
    return np.polyval(RADIUS_TICKS, x), np.polyval(INCLINATION_TICKS, line_y), support


def feature_projection(radius, things_radius, speed, curve_angle, inclinations, iorio_radius, vrot, vc):
    # Reproject on the native rings before interpolating to the feature radii.
    projection = interpolation_weights(things_radius, radius)
    if np.any(np.count_nonzero(projection > 0, axis=0) > 1):
        raise ValueError("The inclination box requires disjoint native-ring interpolation supports")
    used = np.any(projection > 0, axis=0)
    source_angles = things_radius[used] / KPC_PER_ARCSEC
    if source_angles[0] < curve_angle[0] or source_angles[-1] > curve_angle[-1]:
        raise ValueError("Feature radius requires extrapolating the inclination trace")
    inc = np.interp(source_angles, curve_angle, inclinations)
    physical_projection = projection[:, used]
    log_radius = np.log10(radius)
    _, (weights,) = contrast_weights(log_radius, 1)

    def contrast(values):
        return float(weights @ (2 * np.log10(values) - log_radius))

    unshifted = projection @ speed
    ref_projection = np.sin(np.deg2rad(IORIO_INCLINATION))
    reprojected = physical_projection @ (speed[used] * np.sin(np.deg2rad(inc)) / ref_projection)
    # An independent one-pixel displacement at each native ring bounds the
    # effect of tracing the plotted line at finite resolution.
    signs = np.sign(weights @ physical_projection)
    pixels_deg = abs(INCLINATION_TICKS[0])
    box = [contrast(physical_projection @ (speed[used] * np.sin(np.deg2rad(inc + sign * signs * pixels_deg))
                                          / ref_projection)) for sign in (-1, 1)]
    iorio_rotation = np.interp(radius, iorio_radius, vrot)
    iorio_circular = np.interp(radius, iorio_radius, vc)
    return {
        "radius_kpc": radius.tolist(),
        "native_things_angles_arcsec": source_angles.tolist(),
        "native_adopted_inclination_deg": inc.tolist(),
        "things_original_speed_km_s": unshifted.tolist(),
        "things_reprojected_speed_km_s": reprojected.tolist(),
        "things_original_contrast_dex": contrast(unshifted),
        "things_reprojected_contrast_dex": contrast(reprojected),
        "reprojected_contrast_one_pixel_box_dex": box,
        "iorio_rotation_contrast_dex": contrast(iorio_rotation),
        "iorio_circular_contrast_dex": contrast(iorio_circular),
        "iorio_rotation_minus_reprojected_things_dex": contrast(iorio_rotation) - contrast(reprojected),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_archive", type=Path)
    parser.add_argument("feature_json", type=Path)
    parser.add_argument("iorio_table", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    pixels = load_panel(args.source_archive)
    arcsec, inc, support = trace_inclination(pixels)
    things_angle, published_speed, _, _ = digitize_things(args.source_archive)
    features = json.loads(args.feature_json.read_text())
    if features["inputs_sha256"][args.iorio_table.name] != sha256(args.iorio_table):
        raise ValueError("The Iorio profile differs from the archived feature inputs")
    _, _, iorio_radius, circular, _ = iorio_profile(args.iorio_table)
    rotating = np.loadtxt(args.iorio_table, usecols=2)
    cases = {}
    for label, data in features["feature_contrasts"].items():
        radius = np.asarray(data["THINGS"]["radius_kpc"])
        report = feature_projection(radius, things_angle * KPC_PER_ARCSEC, published_speed,
                                    arcsec, inc, iorio_radius, rotating, circular)
        np.testing.assert_allclose(report["things_original_contrast_dex"], data["THINGS"]["contrast_dex"],
                                   atol=1e-12, rtol=0)
        cases[label] = report

    # The well-separated 383.5 arcsec bar in Figure 81 provides a check on
    # the correspondence between the Appendix plot and Figure 15.
    pixel_rows = np.flatnonzero(pixels[430:462, 494] < 90) + 430
    if not (len(pixel_rows) and np.all(np.diff(pixel_rows) == 1)):
        raise ValueError("Could not identify the Figure 81 comparison velocity bar")
    comparison_speed = (557 - np.mean(pixel_rows)) * 60 / (557 - 415)
    result = {
        "inputs_sha256": {str(path.name): sha256(path) for path in (args.source_archive, args.feature_json, args.iorio_table)}
        | {"figuur81.ps": PANEL_SHA256},
        "inclination_plot_resolution_deg_per_pixel": float(abs(INCLINATION_TICKS[0])),
        "inclination_trace": {"radius_arcsec": arcsec.round(3).tolist(), "inclination_deg": inc.round(3).tolist(),
                              "fraction_columns_with_detected_ink": float(support.mean())},
        "outer_figure_correspondence_check": {
            "radius_arcsec": 383.5, "figure81_approximate_speed_km_s": float(comparison_speed),
            "figure15_speed_km_s": float(published_speed[things_angle == 383.5].item()),
        },
        "adopted_iorio_inclination_deg": IORIO_INCLINATION,
        "feature_projection_only_sensitivity": cases,
    }
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
