"""Synthetic G451 fits, for a batch with the full set of view directions."""
from copy import deepcopy
import json
import numpy as np

from test_g451_joint_rar import JointProjectedComparison, rasters
from g451_sky_rotation import AZIMUTHS, INCLINATIONS

checks = JointProjectedComparison()
args = checks.force_fixture(.4)
for level in args[1].values():
    for model in level["models"].values():
        initial, = model["views"]
        model["views"] = [dict(deepcopy(initial), inclination_deg=i, azimuth_deg=a)
                          for i in INCLINATIONS for a in AZIMUTHS]


def test(beams):
    report = checks.beam_result(args, beams)
    assert report["full_direct_coverage"]
    limits = report["matched_velocity_precision"]
    assert limits["tracks"] == len(INCLINATIONS)*len(AZIMUTHS)**2*3**2*4*2
    return limits


beams = rasters(args[1])
full = test(beams)
for row in beams["l12"]["series"][-1]["models"]["q"]["views"][0]["rings"]:
    row["projected_kms"] *= .95
attenuated = test(beams)
assert full["q_above_l"]["open_interval_at_test_error_m_s2"]
assert attenuated["q_above_l"]["open_interval_at_test_error_m_s2"] is None
assert attenuated["q_above_l"]["whole_interval_limit"] is not None

beams = rasters(args[1])
for view, offsets in zip(beams["l13"]["series"][2]["models"]["q"]["views"][:2],
                         ((-.1, .4), (.4, -.1)), strict=True):
    for i, delta in zip((8, 7), offsets, strict=True):
        view["rings"][i]["projected_kms"] *= 10.**((delta-.2)/2)
crossing = test(beams)
assert crossing["q_above_l"]["best"] and crossing["q_above_l"]["whole_interval_limit"] is None
assert crossing["shape"] is None

# Check a coherent radial change and independent, radius-constant calibration.
slope = deepcopy(args)
for level in slope[1].values():
    for view in level["models"]["q"]["views"]:
        for i, row in enumerate(view["rings"]):
            row["projected_kms"] *= 10.**(.2*i)
shape = checks.beam_result(slope, rasters(slope[1]))["matched_velocity_precision"]
for level in slope[1].values():
    for model, scale in (("l", 1.12), ("q", .93)):
        for view in level["models"][model]["views"]:
            for row in view["rings"]:
                row["projected_kms"] *= scale
calibrated = checks.beam_result(slope, rasters(slope[1]))["matched_velocity_precision"]
np.testing.assert_allclose(shape["outer_minus_inner_range_dex"], [.384, .384], rtol=0, atol=1e-12)
np.testing.assert_allclose(shape["shape"]["limiting_fractional_speed_error"],
                           calibrated["shape"]["limiting_fractional_speed_error"], rtol=0, atol=1e-12)
print(json.dumps(dict(synthetic_only=True, unperturbed=full, one_sightline_changed=attenuated,
                      opposite_gradients=crossing, slope=shape, calibrated_slope=calibrated),
                 allow_nan=False, indent=2))
