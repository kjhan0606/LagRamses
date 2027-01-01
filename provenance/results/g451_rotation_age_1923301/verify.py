"""Check the matched-redshift and adjacent-time samples against the three archived pair tables."""
import json
import math
from pathlib import Path


def load(file):
    return json.loads(Path(file).read_text())


def agree(x, y):
    assert math.isclose(x, y, rel_tol=1.e-10, abs_tol=1.e-12), (x, y)


assert __debug__
report = load("comparison.json")
assert report["closest_q_stage"] == "extend"
radii = report["common_resolved_radii_proper_kpc"]
assert radii == [1., 2., 4., 8.]
assert not any(report["common_streaming_pairs_by_q_stage"].values())
samples = report["samples"]
reference = samples["lcdm"]["elapsed_myr"]
print("model   stage   z   Myr   D   HD_km/s/kpc   V_R/(HR) on 1, 2, 4, 8 proper kpc")
for key, model, job in (("lcdm", "l", 1923299), ("q_earlier", "q", 1899844),
                        ("q_later", "q", 1890162), ("q_same_z", "q", 1923299)):
    folder = Path("../g451_pair_update_"+str(job))
    pair = load(folder/"report.json")
    state = pair["models"][model]
    data = load(folder/"measurements.json")
    row = samples[key]
    assert row["stage"] == pair["stage"] and row["model"] == model
    agree(state["aexp"], row["aexp"])
    agree(state["Myr_since_z99"], row["elapsed_myr"])
    assert row["active_stars_box"] == state["active_stars"] == state["births"] == 0
    if model == "q":
        agree(row["elapsed_myr"]-reference, report["q_minus_l_elapsed_myr"][row["stage"]])
    vel = data["fixed_sites"]["expansion"][model]
    h = row["hubble_kms_per_kpc"]
    agree(h, vel["H_kms_kpc"])
    for name, site in row["fixed"].items():
        native = vel["sites"][name]
        assert site["cells"] == native["cells"]
        agree(site["rms_growth_over_H"], 1+native["peculiar_over_H"])
        agree(site["rms_growth_kms_per_kpc"], native["proper_over_H"]*h)
    fit = row["fixed"]["trace"]
    assert fit["cells"] == 2015
    gas = data["centre_rings"][model]
    centre = gas["profiles"][gas["selections"]["tag"]]
    assert row["tagged_peak_box"] == centre["xyz_box"] == state["peaks"]["tag"]["xyz_box"]
    rings = [r for r in centre["rings"] if r["r_kpc"] in radii]
    assert [r["r_kpc"] for r in rings] == radii
    ratios = []
    for r in rings:
        radius = r["r_kpc"]
        assert radius >= 2*r["max_cell_kpc"] and not r["centre_hits"]
        test = row["rings"][str(float(radius))]
        ratios.append(1+r["vr_kms"]/(h*radius))
        agree(test["radial_mean_over_HR"], ratios[-1])
        agree(test["abs_vphi_kms"], abs(r["vphi_kms"]))
    print(model, row["stage"], format(pair["z"], ".5f"), format(row["elapsed_myr"], ".5f"),
          *(format(x, ".7f") for x in (fit["rms_growth_over_H"], fit["rms_growth_kms_per_kpc"], *ratios)))
assert samples["q_earlier"]["elapsed_myr"] < reference < samples["q_later"]["elapsed_myr"]
agree(report["closest_abs_offset_over_l_elapsed"], abs(report["q_minus_l_elapsed_myr"]["extend"])/reference)
