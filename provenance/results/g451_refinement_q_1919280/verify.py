"""Check the compact QUMOND census against the earlier G451 measurement."""
import json
from math import isclose
from pathlib import Path


def check(measured, expected, rel=1e-11):
    if not isclose(measured, expected, rel_tol=rel):
        raise ValueError((measured, expected))


def main():
    result = json.loads(Path("birth_coverage.json").read_text())
    details = result.pop("gas_refinement")
    old = json.loads(Path("../g451_z39_birth_coverage_1918661/birth_coverage.json").read_text())
    if result != old or result["model"] != "q" or result["writer_job"] != "1910324":
        raise ValueError("Different QUMOND census")
    check(result["redshift"], 39)
    if any(result[k] for k in ["stars", "births", "sinks"]) or any(result["cuts"].values()):
        raise ValueError("Populated birth counters")
    if sum(row["leaves"] for row in result["zones"].values()) != result["leaves"]:
        raise ValueError("Incomplete gas census")
    levels = details["parents"]
    if set(levels) != set(map(str, range(12, 20))):
        raise ValueError("Wrong range of AMR levels")
    first = levels["12"]
    if (first["leaves"] != 31078616 or first["tagged_leaves"] != 30958769
            or first["cooling_holdback"]):
        raise ValueError("Unexpected level 12 mesh")
    check(result["nism_cm3"], max(1., 200.*result["nbar_cm3"]))
    check(details["parent_gas_threshold_msun"], 8*details["gas_mass_unit_msun"])
    for level, row in levels.items():
        check(row["gas_threshold_nh_cm3"], 8**(int(level)-12)*first["gas_threshold_nh_cm3"])
        if row["tagged_at_mass_cut"] or row["untagged_at_mass_cut"]:
            raise ValueError("A parent at the gas mass threshold was reported")
        if int(level) > 12 and (row["leaves"] or row["peak_tagged_nh_cm3"] is not None):
            raise ValueError("Unexpected finer leaf")
    check(levels["19"]["gas_threshold_nh_cm3"], 5.*details["birth_mass_floor_nh_cm3"])
    peak = max(result["zones"][zone]["peak"]["nh_cm3"] for zone in ("inside_tagged", "outside_tagged"))
    check(peak, first["peak_tagged_nh_cm3"])
    check(peak/first["gas_threshold_nh_cm3"], first["peak_tagged_gas_over_threshold"])
    print("Position, nH (cm^-3), fraction of L12 mass cut, fraction of star formation density")
    for zone in ("inside_tagged", "outside_tagged"):
        p = result["zones"][zone]["peak"]
        if p["level"] != 12:
            raise ValueError("Peak at different level")
        nh = p["nh_cm3"]
        check(nh/result["nism_cm3"], p["ratio_to_threshold"])
        print(zone, f'{nh:.9f}', f'{nh/first["gas_threshold_nh_cm3"]:.8f}', f'{p["ratio_to_threshold"]:.8f}')


if __name__ == "__main__":
    main()
