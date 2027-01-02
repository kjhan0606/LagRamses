"""Exercise the original G451 reader against the ten archived SPARC intervals."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from g451_epoch_contrasts import contrasts
from g451_paired_sparc import compare, run
from g451_sparc import INPUTS, read_points
from test_g451_paired_sparc import fixture


def injected(lo, hi):
    # The fine reconstruction fixes the exact bracket. Both other grids enclose it.
    inputs, sky, _ = fixture()
    record, profile, _, resolution = inputs
    for m, shift in (("l", .2), ("q", .4)):
        supported = profile["native_streaming_radii_kpc"][m]
        for k, ring in enumerate(profile["models"][m]["rings"]):
            if ring["radius_kpc"] not in supported:
                continue
            inner = ring["radius_kpc"] == supported[0]
            fine = 10.**(hi if inner else lo)
            factor = fine / ring["g_bar"]["fine"]
            ring["g_bar"] = dict(fine=fine, base=fine*(1.02 if inner else .98),
                                 wide=fine*(1.01 if inner else .99))
            ring["g_grav"] = fine * 10.**shift
            ring["g_rot"] *= factor
            ring["vphi_kms"] *= factor**.5
            ring["vc_relative_kms"] *= factor**.5
            for view in sky["models"][m]["views"]:
                view["rings"][k]["projected_kms"] *= factor**.5
    rows = (record, profile, contrasts(profile, sky), resolution)
    return rows, sky


def change(first, second):
    """Change of medians at the same accelerations, including the within-galaxy slope."""
    if not first["galaxies"] or not second["galaxies"]:
        return None
    return dict(at_samples_dex=np.subtract(second["residual_dex"][1], first["residual_dex"][1]).tolist(),
                outer_minus_inner_dex=second["outer_minus_inner_dex"][1]-first["outer_minus_inner_dex"][1])


def exercise(reference, points):
    # Compare to the existing observed curves before using any changed mass-to-light ratio.
    output = []
    for expected in reference:
        lo, _, hi = expected["log_gbar"]
        inputs, sky = injected(lo, hi)
        row, = compare(inputs, lambda: sky, lambda: points)["intervals"]
        observed = row["reference"]
        for key, value in expected.items():
            if observed[key] != value:
                raise ValueError(f"Changed SPARC selection or statistic at {lo} for {key}")
        view, = row["views"]
        delta = [s["fine_median"] for s in view["q_minus_l_dex"]]
        np.testing.assert_allclose(delta, .2, atol=1e-12, rtol=0)
        full, same, alternate = (observed[key] for key in ("strict", "common_ml05", "common_ml07"))
        if same["galaxies"] != alternate["galaxies"]:
            raise ValueError("The M/L comparison must use the same observed galaxies")
        output.append(dict(log_gbar=expected["log_gbar"], strict_count=full["galaxies"],
                           matched_count=same["galaxies"], selection_at_ml05=change(full, same),
                           ml07_minus_ml05_same_galaxies=change(same, alternate),
                           injected_contrast_dex=delta))
    return output


def main(analysis, sparc):
    raw = (sparc/"reference.json").read_bytes()
    if sha256(raw).hexdigest() != "a2d560c2704d446aab9fb0700d1c6d4d01ddd0e20f117dad03610255e429416e":
        raise ValueError("Different reference grid")
    old = json.loads(raw)
    if old["inputs_sha256"] != INPUTS or len(old["intervals"]) != 10:
        raise ValueError("Different SPARC source sample or intervals")
    replay = [run(analysis, k, sparc) for k in ("1923728", "1923742")]
    if any(r["status"] != "no_stars" or r["intervals"] for r in replay):
        raise ValueError("Unexpected G451 stellar measurement")
    return dict(original_g451=replay, inputs=INPUTS, intervals=exercise(old["intervals"], read_points(sparc)),
                scope="The mass-to-light and selection shifts use observed SPARC data. The imposed 0.2 dex "
                      "contrast checks interpolation with artificial discs. It is not a G451 measurement.")


if __name__ == "__main__":
    print(json.dumps(main(*map(Path, sys.argv[1:])), indent=2, allow_nan=False))
