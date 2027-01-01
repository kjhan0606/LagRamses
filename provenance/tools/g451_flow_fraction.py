"""Bound the weight of non-expanding or azimuthally dominated samples in G451 rings."""
import csv
import json
import math
from pathlib import Path
import sys

from ramses_snapshot_units import expansion_kinematics, M_PER_KPC, proper_radial_moments


def upper_weight(mean, scatter, transverse_rms):
    """Upper bound on Pr(V_R <= |V_phi|), with no covariance assumption."""
    if not all(map(math.isfinite, (mean, scatter, transverse_rms))) or min(scatter, transverse_rms) < 0:
        raise ValueError("Invalid radial or azimuthal moment")
    if mean <= transverse_rms:
        return 1.
    norm = math.hypot(mean, scatter)
    x, y, z = mean/norm, scatter/norm, transverse_rms/norm
    # mean sqrt(p) <= transverse_rms + scatter sqrt(1-p).
    return min(1., (x*z + y*math.sqrt(max(0., (1-z)*(1+z))))**2)


def ring_metrics(ring, hubble, background):
    r = ring["r_kpc"]
    pec, rms = ring["vr_kms"], ring["vr_rms_kms"]
    mu, proper_rms = proper_radial_moments(pec, rms, hubble*r)
    scatter = math.sqrt(max(0., (rms-abs(pec))*(rms+abs(pec))))
    phi, sigma = ring["vphi_kms"], ring["sigma_phi_kms"]
    g = ring["inward_m_s2"] + background*r
    if (not all(map(math.isfinite, (phi, sigma, r, g, hubble, ring["max_cell_kpc"])))
            or sigma < 0 or min(r, hubble, ring["max_cell_kpc"]) <= 0):
        raise ValueError("Invalid ring or cosmology")
    vt = math.hypot(phi, sigma)
    force = g*r*M_PER_KPC/1e6
    return dict(resolved=not ring["centre_hits"] and r >= 2*ring["max_cell_kpc"],
                vr_proper_mean_kms=mu, vr_proper_rms_kms=proper_rms, vphi_rms_kms=vt,
                nonexpanding_upper=upper_weight(mu, scatter, 0.),
                vr_le_abs_vphi_upper=upper_weight(mu, scatter, vt),
                relative_inward_m_s2=g,
                streaming_over_gravity=phi**2/force if g > 0 else None,
                second_moment_over_gravity=vt**2/force if g > 0 else None)


def evaluate(rows, frames, headers):
    """Join the compact moment and force records, including every centre exactly once."""
    output = []
    pending = {(epoch, model, name, ring["r_kpc"]): ring
               for (epoch, model), entry in frames.items()
               for name, profile in entry["profiles"].items() for ring in profile["rings"]}
    for row in rows:
        epoch, model, name = (row[k] for k in ("epoch", "model", "centre"))
        radius = float(row["radius_proper_kpc"])
        ring = pending.pop((epoch, model, name, radius))
        h = headers[model]
        redshift = float(row["redshift"])
        hubble, bg = expansion_kinematics(1./(1.+redshift), h["H0"], h["omega_m"], h["omega_l"], h["omega_k"])
        data = ring_metrics(ring, hubble, bg)
        for key, value in [("hubble_speed_kms", hubble*radius), ("vphi_kms", ring["vphi_kms"]),
                           ("sigma_phi_kms", ring["sigma_phi_kms"]), ("vr_mean_peculiar_kms", ring["vr_kms"]),
                           ("vr_rms_peculiar_kms", ring["vr_rms_kms"]),
                           ("vr_mean_proper_kms", data["vr_proper_mean_kms"]),
                           ("vr_rms_proper_kms", data["vr_proper_rms_kms"])]:
            if not math.isclose(float(row[key]), value, rel_tol=1e-7, abs_tol=1e-12):
                raise ValueError(f"Different ring measurements for {epoch}/{model}/{name}/{radius}/{key}")
        if row["resolved"] != str(data["resolved"]):
            raise ValueError("Inconsistent resolution flag")
        output.append(dict(epoch=epoch, redshift=redshift, model=model, centre=name, radius_kpc=radius,
                           tag_centre=name == frames[epoch, model]["selections"]["tag"], **data))
    if pending:
        raise ValueError("Missing velocity rows")
    return output


def summary(rows):
    resolved = [r for r in rows if r["resolved"]]
    def maxima(subset):
        return {key: max((r[key] for r in subset if r[key] is not None), default=None)
                for key in ("nonexpanding_upper", "vr_le_abs_vphi_upper",
                            "streaming_over_gravity", "second_moment_over_gravity")}
    return dict(total=len(rows), resolved=len(resolved),
                inward_force=sum(r["relative_inward_m_s2"] > 0 for r in resolved),
                max_resolved=maxima(resolved), max_tag=maxima([r for r in resolved if r["tag_centre"]]))


def main(source):
    original = json.loads((source/"centre_rings.json").read_text())
    frames = {(e,m): original[e][m] for e in ("epoch","resume","extend") for m in "lq"}
    paired = json.loads((source/"paired_z49.json").read_text())
    frames.update({("z49",m): paired["centre_rings"][m] for m in "lq"})
    frames["z39","q"] = json.loads((source/"qumond_z39.json").read_text())["qumond"]["frames"]
    with (source/"rings.csv").open() as handle:
        results = evaluate(csv.DictReader(handle), frames, json.loads(Path("headers.json").read_text()))
    if len(results) != 162:
        raise ValueError("Unexpected G451 sample")
    groups = {e+"_"+m: summary([r for r in results if (r["epoch"],r["model"]) == (e,m)]) for e,m in frames}
    for key, group in groups.items():
        if not group["resolved"] or group["max_tag"]["vr_le_abs_vphi_upper"] is None:
            raise ValueError("Missing resolved tagged measurements at "+key)
    with Path("bounds.csv").open("x") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print(json.dumps(groups, indent=2, allow_nan=False))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
