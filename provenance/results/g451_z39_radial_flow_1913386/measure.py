"""Measure proper radial speeds in the verified G451 QUMOND rings."""

import argparse
import json
import math
from pathlib import Path


def cosmology(path):
    keys = ("aexp", "H0", "omega_m", "omega_l", "omega_k")
    result = {}
    for line in path.read_text().splitlines():
        key, _, value = line.partition("=")
        if key.strip() in keys:
            result[key.strip()] = float(value.strip().replace("D", "E"))
    if set(result) != set(keys) or not all(map(math.isfinite, result.values())):
        raise ValueError("Missing or invalid checkpoint cosmology")
    return result


def measure(q, background):
    a = background["aexp"]
    if not math.isclose(a, q["state"]["aexp"], rel_tol=1e-12):
        raise ValueError("Gas measurements and checkpoint cosmology differ in epoch")
    hubble = background["H0"] / 1000 * math.sqrt(
        background["omega_m"] / a**3 + background["omega_k"] / a**2 + background["omega_l"]
    )
    rows = []
    for centre, profile in q["frames"]["profiles"].items():
        flags = q["rotation"][centre]["samples"]
        rings = profile["rings"]
        if len(rings) != len(flags):
            raise ValueError("Missing entries in the verified ring selection")
        for ring, selection in zip(rings, flags):
            radius = ring["r_kpc"]
            if radius != selection["radius_proper_kpc"]:
                raise ValueError("Ring radii differ from the verified resolution cut")
            spatial = not {"centre_cell", "radial_resolution"}.intersection(selection["flags"])
            radial = ring["vr_kms"]
            expansion = hubble * radius
            rows.append(dict(centre=centre, radius_proper_kpc=radius, resolved=spatial,
                             peculiar_radial_kms=radial, hubble_radial_kms=expansion,
                             proper_radial_kms=radial + expansion, peculiar_to_hubble=radial / expansion,
                             inward_differential_acceleration_m_s2=ring["inward_m_s2"],
                             nonpositive_inward_azimuths=ring["nonpositive_inward_samples"]))
    resolved = [r for r in rows if r["resolved"]]
    if not resolved:
        raise ValueError("No ring satisfies the spatial resolution cut")
    ratio = [1 + r["peculiar_to_hubble"] for r in resolved]
    return dict(cosmology=background, redshift=1/a-1, hubble_kms_per_proper_kpc=hubble,
                total_rings=len(rows), resolved_rings=len(resolved),
                outward_radial_mean_rings=sum(r["peculiar_radial_kms"] > 0 for r in resolved),
                outward_differential_acceleration_rings=sum(
                    r["inward_differential_acceleration_m_s2"] < 0 for r in resolved),
                proper_to_hubble_range=[min(ratio), max(ratio)], samples=rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kinematics", type=Path)
    ap.add_argument("info", type=Path)
    args = ap.parse_args()
    print(json.dumps(measure(json.loads(args.kinematics.read_text())["qumond"],
                             cosmology(args.info)), indent=2, allow_nan=False))
