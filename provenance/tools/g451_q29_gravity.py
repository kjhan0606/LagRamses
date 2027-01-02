"""G451 gravity at fixed proper radii, with and without reselecting the peak."""
import json
import math
from pathlib import Path

from ramses_snapshot_units import M_PER_KPC, expansion_kinematics
from zoom_paired_ages import read_info


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def background(info):
    a, h0, m, v, k = (info[key] for key in ("aexp", "H0", "omega_m", "omega_l", "omega_k"))
    h, bg = expansion_kinematics(a, h0, m, v, k)
    # Independent dimensionless form of -a_ddot / (a H^2).
    q = (.5*m - v*a**3)/(m + k*a + v*a**3)
    check(math.isclose(bg*M_PER_KPC/(1000*h)**2, q, rel_tol=1e-12, abs_tol=1e-15),
          "Inconsistent acceleration units")
    return dict(h_kms_kpc=h, inward_per_kpc=bg, q=q)


def measure(row, bg):
    r = row["r_kpc"]
    width = row["max_cell_kpc"]
    g, vr = row["inward_m_s2"], row["vr_kms"]
    check(all(map(math.isfinite, (r, width, g, vr))) and min(r, width) > 0
          and 0 <= row["centre_hits"] <= 64, "Bad sample")
    if row["centre_hits"] or r < 2*width:
        return None
    h = bg["h_kms_kpc"]
    scale = (1000*h)**2*r/M_PER_KPC
    homogeneous = bg["inward_per_kpc"]*r
    # The homogeneous term is the same at all azimuths on one ring.
    return dict(r_kpc=r, pec_si=g, bg_si=homogeneous, relative_si=g+homogeneous,
                pec_over_H2R=g/scale, relative_over_H2R=(g+homogeneous)/scale,
                opposed_fraction=-g/homogeneous if homogeneous > 0 else None,
                vr_pec_kms=vr, vr_proper_kms=vr+h*r, vr_pec_over_HR=vr/(h*r))


def profile(frame, bg):
    check(frame["status"] == "measured" and math.isclose(
        frame["hubble_kms_per_kpc"], bg["h_kms_kpc"], rel_tol=2e-12), "Inconsistent frame")
    rings = frame["profile"]["rings"]
    check([r["r_kpc"] for r in rings] == [.25, .5, 1., 2., 4., 8.], "Incomplete profile")
    return {row["r_kpc"]: row for ring in rings if (row := measure(ring, bg)) is not None}


def changes(old, fixed, current):
    joint = sorted(old.keys() & fixed.keys() & current.keys())
    check(joint, "No common resolved radii")
    rows = []
    for r in joint:
        out = {"r_kpc": r}
        for key in ("pec_si", "pec_over_H2R", "relative_over_H2R", "vr_pec_over_HR"):
            a, b, c = (x[r][key] for x in (old, fixed, current))
            out[key] = dict(fixed_position=b-a, reselection=c-b, peak_to_peak=c-a)
        rows.append(out)
    return rows


def plane_angle(first, second):
    a, b = (fr["profile"]["j_kpc_kms"] for fr in (first, second))
    check(len(a) == len(b) == 3 and all(map(math.isfinite, [*a, *b]))
          and min(math.hypot(*a), math.hypot(*b)) > 0, "Undefined plane")
    cos = sum(x*y for x, y in zip(a, b))/(math.hypot(*a)*math.hypot(*b))
    return math.degrees(math.acos(min(1., abs(cos))))


def analyze(data, ref, headers):
    check((data["writer"], data["model"], data["state"]["step"], data["azimuths"]) ==
          (1913546, "q", 959, 64), "Wrong QUMOND measurement")
    bg = {}
    for z, step in [(39, 779), (29, 959)]:
        meta = headers[z]
        check(math.isclose(meta["aexp"], 1/(z+1), rel_tol=1e-12) and
              meta["nstep_coarse"] == step, "Wrong epoch")
        bg[z] = background(meta)
    check(all(headers[39][k] == headers[29][k] for k in ("H0","omega_m","omega_l","omega_k")),
          "Background changed")
    unique, sites = {}, {}
    for label in ("tag", "full", "intersection"):
        comparison = data["comparison_z29"][label]
        a = data["reference_z39"][label]
        b, c = comparison["previous_position"], comparison["new_peak"]
        check(a["profile"]["xyz_box"] == b["profile"]["xyz_box"] and
              c["profile"]["xyz_box"] == data["state"]["peaks"][label]["xyz_box"], "Wrong centre")
        old, fixed, current = profile(a, bg[39]), profile(b, bg[29]), profile(c, bg[29])
        for frame, rings in ((b, fixed), (c, current)):
            pos = tuple(frame["profile"]["xyz_box"])
            check(unique.setdefault(pos, rings) == rings, "Disagreement at coincident positions")
        sites[label] = dict(separation_kpc=comparison["separation_at_z29_proper_kpc"],
                            fixed_plane_change_deg=plane_angle(a, b),
                            reselection_plane_change_deg=plane_angle(b, c),
                            z39=list(old.values()), fixed_z29=list(fixed.values()),
                            peak_z29=list(current.values()), changes=changes(old, fixed, current))
        if label == "tag":
            benchmark = ref["runs"]["qumond_z39"]["rings"]
            check(set(old) == {t["radius_proper_kpc"] for t in benchmark}, "Reference radii")
            for t in benchmark:
                row = old[t["radius_proper_kpc"]]
                for name, key in (("pec_si", "peculiar_inward_m_s2"), ("bg_si", "background_inward_m_s2"),
                                  ("relative_si", "relative_gravity_inward_m_s2"),
                                  ("relative_over_H2R", "relative_gravity_inward_over_H2R")):
                    check(math.isclose(row[name], t[key], rel_tol=2e-12), "z39 benchmark mismatch")
    rows = [row for rings in unique.values() for row in rings.values()]
    check(len(unique) == 5 and len(rows) == 19, "Unexpected z29 coverage")
    counts = dict(centres=len(unique), rings=len(rows),
                  peculiar_outward=sum(x["pec_si"] < 0 for x in rows),
                  relative_inward=sum(x["relative_si"] > 0 for x in rows),
                  mean_proper_expansion=sum(x["vr_proper_kms"] > 0 for x in rows))
    limits = {}
    for k in ("relative_over_H2R", "opposed_fraction", "vr_pec_over_HR"):
        vals = [row[k] for row in rows]
        limits[k] = [min(vals), max(vals)]
    return dict(sign="Gravity positive inward, speed positive outward", background=bg,
                counts_z29=counts, ranges_z29=limits, sites=sites)


if __name__ == "__main__":
    result = analyze(json.loads(Path("kinematics.json").read_text()),
                     json.loads(Path("reference.json").read_text()),
                     {z: read_info(Path(f"z{z}.info")) for z in (39, 29)})
    print(json.dumps(result, allow_nan=False, indent=2))
