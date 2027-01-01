"""Restore the homogeneous acceleration in the archived G451 pre-stellar rings."""

import json
import math
from pathlib import Path

KPC_M = 3.085677581491367e19
HERE = Path(__file__).resolve().parent
RADII = (1.0, 2.0, 4.0, 8.0)


def read_json(name):
    return json.loads((HERE.parent / name).read_text())


def background(label, expected_z, archived_hubble=None):
    """Evaluate the matter, curvature and cosmological-constant expansion."""
    keys = {"aexp", "H0", "omega_m", "omega_l", "omega_k"}
    values = {}
    for line in (HERE / f"{label}.info.txt").read_text().splitlines():
        key, sep, value = line.partition("=")
        if sep and key.strip() in keys:
            values[key.strip()] = float(value)
    a = values["aexp"]
    redshift = 1.0 / a - 1.0
    matter = values["omega_m"] / a**3
    curvature = values["omega_k"] / a**2
    vacuum = values["omega_l"]
    e2 = matter + curvature + vacuum
    hubble = values["H0"] * math.sqrt(e2) / 1000.0
    if not math.isclose(redshift, expected_z, rel_tol=2e-12):
        raise ValueError(f"Wrong epoch in {label}")
    if archived_hubble is not None and not math.isclose(hubble, archived_hubble, rel_tol=2e-12):
        raise ValueError(f"Wrong expansion rate in {label}")
    return {
        "redshift": redshift,
        **values,
        "H_km_s_per_proper_kpc": hubble,
        "background_inward_over_H2R": (0.5 * matter - vacuum) / e2,
    }


def radial_acceleration(cosmology, native):
    """Return signed components with the inward direction positive."""
    factor = cosmology["background_inward_over_H2R"]
    values = []
    for radius, peculiar in zip(RADII, native, strict=True):
        h2r = (1000 * cosmology["H_km_s_per_proper_kpc"]) ** 2 * radius / KPC_M
        background_force = factor * h2r
        values.append(
            {
                "radius_proper_kpc": radius,
                "peculiar_inward_m_s2": peculiar,
                "background_inward_m_s2": background_force,
                "relative_gravity_inward_m_s2": peculiar + background_force,
                "peculiar_inward_over_H2R": peculiar / h2r,
                "relative_gravity_inward_over_H2R": peculiar / h2r + factor,
            }
        )
    return values


def native_values(case, model):
    rings = case["models"][model]["windows"]["base"]["rings"]
    if tuple(row["radius_proper_kpc"] for row in rings) != RADII:
        raise ValueError("The four native ring radii differ")
    return [row["native_m_s2"] for row in rings]


def report():
    paired = read_json("g451_cdm_force_1916958/cdm_force.json")
    q = read_json("g451_z39_parent_rings_1917781/native_rings.json")
    early_q, late_q = q["redshifts"]
    tagged = q["sites"]["tag"]
    if (tuple(row["radius_proper_kpc"] for row in tagged) != RADII
            or not math.isclose(paired["redshift"], early_q, rel_tol=2e-12)):
        raise ValueError("The archived epochs or ring radii differ")
    q_early = [ring["earlier_inward_m_s2"] for ring in tagged]
    if not all(math.isclose(a, b, rel_tol=2e-12) for a, b in zip(
            q_early, native_values(paired, "q"), strict=True)):
        raise ValueError("Independent native QUMOND ring medians disagree")
    runs = {}
    for label, redshift, recorded_h, values in (
        ("lcdm_z48.982", early_q, None, native_values(paired, "l")),
        ("qumond_z48.982", early_q, q["H_km_s_per_proper_kpc"][0], q_early),
        ("qumond_z39", late_q, q["H_km_s_per_proper_kpc"][1],
         [ring["later_inward_m_s2"] for ring in tagged]),
    ):
        cosmology = background(label, redshift, recorded_h)
        table = radial_acceleration(cosmology, values)
        runs[label] = {"background": cosmology, "rings": table}
    for label, epoch in (("qumond_z48.982", "earlier"), ("qumond_z39", "later")):
        for row, old in zip(runs[label]["rings"], tagged, strict=True):
            if not math.isclose(row["peculiar_inward_over_H2R"], old[f"{epoch}_inward_over_H2R"],
                                rel_tol=2e-9):
                raise ValueError("The archived normalized peculiar force was not recovered")
    return {
        "sign": "Positive is inward",
        "scope": "Relative gravitational acceleration at the independently selected tagged gas peaks.",
        "runs": runs,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
