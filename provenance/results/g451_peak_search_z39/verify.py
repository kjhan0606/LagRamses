"""Check existing G451 density maxima at a common hydrogen mass fraction."""
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def read(folder, name):
    path = ROOT / folder / name
    contents = path.read_bytes()
    line = hashlib.sha256(contents).hexdigest() + "  " + name
    assert line in (path.parent / "artifacts.sha256").read_text().splitlines()
    return json.loads(contents)


def compare(job):
    folder = f"g451_pair_update_{job}"
    measurements = read(folder, "measurements.json")
    models = read(folder, "report.json")["models"]
    if job == 1872055:
        coverage = read("g451_sf_coverage_1884299", "coverage.json")["extend"]
    else:
        coverage = measurements["fixed_sites"]["coverage"]
    for model, label in (("l", "LCDM"), ("q", "QUMOND")):
        conditions = measurements["conditions"][model]
        report = models[model]
        zones = coverage[model]["zones"]
        inner = zones["inside_tagged"]["peak"]
        outer = zones["outside_tagged"]["peak"]
        assert inner["tracer"] > 0.5 and outer["tracer"] > 0.5
        peak = max(inner, outer, key=lambda x: x["nh_cm3"])
        # The kinematic selection uses the chemical abundance. Check the
        # coordinates before quoting separations for a fixed abundance.
        assert report["peaks"]["tag"]["xyz_box"] == peak["xyz_box"]
        assert report["peaks"]["full"]["xyz_box"] == inner["xyz_box"]
        delta = [math.remainder(x - y, 1.0)
                 for x, y in zip(inner["xyz_box"], peak["xyz_box"])]
        distance = math.hypot(*delta) * report["box_kpc"]
        assert math.isclose(distance, report["tag_to_full_kpc"])
        density = peak["nh_cm3"]
        assert math.isclose(density, conditions["peak_sf_nh_cm3"])
        maximum = max(row["peak"]["nh_cm3"] for row in zones.values() if row["peak"])
        cuts = conditions["tagged_cuts"]
        total = sum(conditions["tagged_by_level"].values())
        assert sum(zones[k]["leaves"] for k in ("inside_tagged", "outside_tagged")) == total
        assert total == cuts["cool"] and cuts["dense"] == 0
        assert maximum < conditions["nism_cm3"]
        assert conditions["active_stars"] == conditions["cumulative_births"] == 0
        print(job, label, f'{conditions["z"]:.5f}', f'{inner["nh_cm3"]:.9f}',
              f'{density:.9f}', f'{100*(density/inner["nh_cm3"]-1):.5f}',
              f'{distance:.4f}', f'{density/conditions["nbar_cm3"]:.6f}',
              f'{maximum:.9f}', f'{100*maximum/conditions["nism_cm3"]:.5f}',
              conditions["finest_tagged_level"], f'{conditions["finest_tagged_pc"]:.3f}',
              sep="\t")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    print("job\tmodel\tz\tinside_cm3\ttagged_cm3\tincrease_pct\tseparation_kpc"
          "\ttagged_over_mean\tbox_cm3\tbox_pct_threshold\tlevel\twidth_pc")
    for job_id in (1872055, 1890162, 1923299):
        compare(job_id)
