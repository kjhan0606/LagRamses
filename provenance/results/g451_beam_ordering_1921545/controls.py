"""Generate the synthetic sign tests in the receipt. No G451 simulation is read."""
import json
from test_g451_joint_rar import JointProjectedComparison, rasters

checks = JointProjectedComparison()
args = checks.force_fixture(.4)
beams = rasters(args[1])
result = dict(same=checks.beam_result(args, beams))
for row in beams["l12"]["series"][-1]["models"]["q"]["views"][0]["rings"]:
    row["projected_kms"] *= .5
result["reversed_at_low_resolution"] = checks.beam_result(args, beams)
beams = rasters(args[1])
for sky, desired in zip(beams["l13"]["series"][1:], ((-.1, .4), (.4, -.1)), strict=True):
    view = sky["models"]["q"]["views"][0]
    for i, offset in zip((8, 7), desired, strict=True):
        view["rings"][i]["projected_kms"] *= 10.**((offset - .2)/2.)
result["crossings"] = checks.beam_result(args, beams)
print(json.dumps(result, allow_nan=False, indent=2))
