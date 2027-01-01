"""Compare G451 rotation-curve slopes on adjacent common proper radii."""
import json
import math
from pathlib import Path
from statistics import median
import sys

from rar_zoom_matched_rar import empirical_log_g, streaming_radii_by_model


def slope(speed, span):
    return math.log10(abs(speed[1] / speed[0])) / span


def envelope(left, right):
    """Each model defines azimuth in its own stellar plane."""
    return dict(min=min(right) - max(left), max=max(right) - min(left),
                median_difference=median(right) - median(left))


def sightlines(sky, stage, radii, model):
    if sky["status"] != "evaluated" or sky["stage"] != stage or sky["radii_kpc"] != radii:
        raise ValueError("Different projection epoch or radii")
    result = {}
    for view in sky["models"][model]["views"]:
        key = view["inclination_deg"], view["azimuth_deg"]
        if key in result:
            raise ValueError("Repeated sightline")
        speeds = []
        for row, radius in zip(view["rings"], radii, strict=True):
            if row["status"] != "ok":
                speeds.append(None)
                continue
            if row["radius_kpc"] != radius or not math.isfinite(row["projected_kms"]):
                raise ValueError("Invalid fit at the requested radius")
            speeds.append(row["projected_kms"])
        result[key] = speeds
    return result


def paired_slopes(series, native, start, inc, span):
    """Use the same azimuth at both radii, before pixelization and at every beam width."""
    models = {}
    for m in "lq":
        curves = []
        for angle in sorted(series[0][m]):
            if angle[0] != inc:
                continue
            speeds = [item[m][angle][start:start+2] for item in series]
            if any(v is None or v * native[m]["vphi_kms"][0] <= 0 for pair in speeds for v in pair):
                continue
            curves.append(dict(azimuth_deg=angle[1], speeds_kms=speeds,
                               slopes=[slope(pair, span) for pair in speeds]))
        models[m] = curves
    result = dict(inclination_deg=inc, models=models, q_minus_l=[])
    if all(models.values()):
        for i in range(len(series)):
            change = envelope(*([row["slopes"][i] for row in models[m]] for m in "lq"))
            # g_rot = V^2/R. The -1 in its log slope cancels between the two models.
            ref = [native[m]["reference_slope"] for m in "lq"]
            drift = None
            if all(ref):
                delta = envelope(*(list(row.values()) for row in ref))
                drift = dict(min=2*change["min"] - delta["max"], max=2*change["max"] - delta["min"],
                             fine_median_difference=2*change["median_difference"] - (ref[1]["fine"] - ref[0]["fine"]))
            result["q_minus_l"].append(dict(velocity_slope=change, rar_residual_slope=drift))
    return result


def compare(native, direct=None, beams=None):
    """Compare shape independently of any constant multiplicative velocity scale."""
    radii = native["proper_radii_kpc"]
    stage = native["stage"]
    result = dict(stage=stage, aexp=native["aexp"], intervals=[], status="no_stellar_pair")
    models = native["models"]
    if any(row["status"] != "stellar_frame" or row["stars"] <= 0 for row in (models[m] for m in "lq")):
        if direct is not None or beams is not None:
            raise ValueError("Projected curves without two stellar frames")
        return result
    if not all(math.isfinite(x) and x > 0 for x in radii) or sorted(set(radii)) != radii:
        raise ValueError("Expected increasing proper radii")
    support = streaming_radii_by_model(native)
    for m in "lq":
        rows = models[m]["rings"]
        if ([r["radius_kpc"] for r in rows] != radii or
                {r["radius_kpc"] for r in rows if not r["flags"]} != support[m]):
            raise ValueError("Different native radii or quality mask")
    skies = [] if direct is None else [direct]
    widths = []
    if beams is not None:
        if direct is None or beams["stage"] != stage or beams["status"] != "evaluated":
            raise ValueError("Missing direct comparison or wrong beam series")
        widths = [item["beam_fwhm_proper_kpc"] for item in beams["series"]]
        if not widths or widths[0] != 0 or sorted(set(widths)) != widths or not all(map(math.isfinite, widths)):
            raise ValueError("Expected one unsmoothed raster followed by increasing beam widths")
        skies.extend(beams["series"])
    views = [{m: sightlines(sky, stage, radii, m) for m in "lq"} for sky in skies]
    if any(v[m].keys() != views[0][m].keys() for v in views for m in "lq"):
        raise ValueError("Different viewing directions across beam widths")
    inclinations = sorted({inc for v in views for m in "lq" for inc, _ in v[m]})
    result.update(series=(["direct"] if skies else []) + [f"raster_fwhm_{w:g}_kpc" for w in widths],
                  scope=("Signed velocities use each stellar spin axis. Slopes use log10 speed versus "
                         "log10 proper radius. RAR residuals use gas and stars. Envelopes vary the two "
                         "azimuths and baryonic grids independently at fixed inclination."))
    common = support["l"] & support["q"]
    for i, (a, b) in enumerate(zip(radii, radii[1:])):
        if not {a, b} <= common:
            continue
        span = math.log10(b/a)
        local = {}
        for m in "lq":
            first, last = models[m]["rings"][i:i+2]
            v = [first["vphi_kms"], last["vphi_kms"]]
            if not all(map(math.isfinite, v)):
                raise ValueError("Nonfinite gas velocity")
            if v[0]*v[1] <= 0:
                break
            relative = [first["vc_relative_kms"], last["vc_relative_kms"]]
            ref = {}
            if first["source_window"] == last["source_window"]:
                for grid in ("fine", "base", "wide"):
                    g = [row["g_bar"][grid] for row in (first, last)]
                    if not all(math.isfinite(x) and x > 0 for x in g):
                        raise ValueError("Invalid baryonic acceleration")
                    ref[grid] = float((empirical_log_g(g[1]) - empirical_log_g(g[0])) / span)
            local[m] = dict(vphi_kms=v, vc_relative_kms=relative, velocity_slope=slope(v, span),
                            relative_force_speed_slope=slope(relative, span) if None not in relative else None,
                            reference_slope=ref)
        if len(local) != 2:
            continue
        differences = {k: (local["q"][k] - local["l"][k] if all(local[m][k] is not None for m in "lq") else None)
                       for k in ("velocity_slope", "relative_force_speed_slope")}
        observed = [paired_slopes(views, local, i, inc, span) for inc in inclinations]
        result["intervals"].append(dict(radii_proper_kpc=[a, b], models=local,
                                        q_minus_l=differences, inclinations=observed))
    matched = any(row["q_minus_l"] for item in result["intervals"] for row in item["inclinations"])
    result["status"] = ("matched_views" if matched else "native_only" if result["intervals"]
                        else "no_shared_radial_interval")
    return result


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3, 4):
        raise SystemExit("Expected stellar_rar.json [projected_rotation.json [beam_rotation.json]]")
    print(json.dumps(compare(*(json.loads(Path(x).read_text()) for x in sys.argv[1:])),
                     indent=2, allow_nan=False))
