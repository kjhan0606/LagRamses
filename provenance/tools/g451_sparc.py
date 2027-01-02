"""SPARC context for the outward-declining, projected G451 RAR.

Interpolate the logarithm of the measured acceleration, not its residual.
Each admitted galaxy supplies one connected branch for the whole interval.
"""
import csv
import hashlib
import json
import math
import sys
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal
from itertools import groupby, pairwise
from pathlib import Path

import numpy as np

from ramses_snapshot_units import M_PER_KPC
from rar_zoom_matched_rar import G_DAGGER, empirical_log_g


INPUTS = {
    "candidate_rows.csv": "93e4938e9526f1f71fb5e2f74dfeae07bc1346ce4faf7e7192ba2b7b0abeef6d",
    "MassModels_Lelli2016c.mrt": "9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c",
    "SPARC_Lelli2016c.mrt": "5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243",
}
RANGE = (.25, 20.87)  # proper kpc, same endpoints as g451_rar_epoch.L13_RADII_KPC
# Descriptive intervals only. Actual measurements use the G451 endpoints.
GRID = np.arange(-12.5, -9.99, .25)


@dataclass(frozen=True)
class Point:
    galaxy: str
    index: int
    radius: float
    log_obs: float
    bar: float
    bar_high_ml: float
    strict: bool
    unique: bool


def baryons(r, gas, disc, bulge, ml):
    v2 = gas*abs(gas) + ml*disc*abs(disc) + .7*bulge*abs(bulge)
    return v2 * 1.e6/(r*M_PER_KPC)


def read_points(directory):
    """Reuse the already inspected velocity sample. No anonymous row assignments."""
    for name, digest in INPUTS.items():
        if hashlib.sha256((directory / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed SPARC input {name}")
    catalogue = {}
    for line in (directory/"SPARC_Lelli2016c.mrt").read_text().splitlines()[98:]:
        if line.strip():
            s = line.split()
            catalogue[s[0]] = (float(s[5]), int(s[17]), s[18])
    # Only name and printed radius are needed for excluded source rows.
    original = [(s[0], float(s[2])) for line in
                (directory/"MassModels_Lelli2016c.mrt").read_text().splitlines()[25:]
                if len(s := line.split()) == 10]
    repeats = Counter(original)
    points = []
    with (directory/"candidate_rows.csv").open() as f:
        for row in csv.DictReader(f):
            name, i = row["galaxy"], int(row["source_row_index"])
            inc, quality, _ = catalogue[name]
            r, v, gas, disc, bulge = (float(row[k]) for k in
                ("radius_kpc", "vobs_km_s", "vgas_km_s", "vdisk_km_s", "vbul_km_s"))
            if (not 0 <= i < len(original) or original[i] != (name, r)
                    or (points and i <= points[-1].index)
                    or (inc, quality) != (float(row["inclination_deg"]), int(row["quality"]))
                    or not (inc >= 30 and quality in (1, 2) and r > 0 and v > 0)):
                raise ValueError(f"Unexpected identified SPARC row {i}")
            # Compare decimal values as printed, including the exact 10% boundary.
            ten_err = 10 * Decimal(row["vobs_error_km_s"])
            vel = Decimal(row["vobs_km_s"])
            obs = v**2 * 1.e6/(r*M_PER_KPC)
            bar = baryons(r, gas, disc, bulge, .5)
            if (not 0 <= ten_err <= vel or not bar > 0
                    or not math.isclose(obs, float(row["gobs_m_s2"]), rel_tol=1.e-12)
                    or not math.isclose(bar, float(row["gbar_m_s2"]), rel_tol=1.e-12)):
                raise ValueError(f"Unverified SPARC acceleration at row {i}")
            points.append(Point(name, i, r, math.log10(obs), bar, baryons(r, gas, disc, bulge, .7),
                                ten_err < vel, repeats[name, r] == 1))
    if (len(catalogue), len(original), len(points), len({p.galaxy for p in points}),
            sum(p.strict for p in points)) != (175, 3391, 2700, 149, 2694):
        raise ValueError("Unexpected SPARC inventory")
    return points, {g: v[-1] for g, v in catalogue.items()}


def branches(points, *, inclusive=False, paired_ml=False):
    """Split at rejected rows, duplicated radii, gaps or reversals in g_bar."""
    def allowed(p):
        return (p.unique and (inclusive or p.strict) and RANGE[0] <= p.radius <= RANGE[1]
                and p.bar > 0 and (not paired_ml or p.bar_high_ml > 0))

    result = {}
    for name, rows in groupby(points, key=lambda p: p.galaxy):
        if name in result:
            raise ValueError("A galaxy occurs in disjoint blocks")
        pieces = result[name] = []
        for p, q in pairwise(rows):
            if (q.index == p.index+1 and allowed(p) and allowed(q)
                    and p.radius < q.radius and p.bar > q.bar
                    and (not paired_ml or p.bar_high_ml > q.bar_high_ml)):
                if pieces and pieces[-1][-1] == p:
                    pieces[-1].append(q)
                else:
                    pieces.append([p, q])
    return result


def targets(lo, hi):
    if not 0 < lo < hi <= G_DAGGER:
        raise ValueError("Invalid low-acceleration interval")
    return np.linspace(math.log10(lo), math.log10(hi), 3)


def evaluate(piece, x, high_ml=False):
    """A descending branch must enclose all samples. No extrapolation."""
    if not piece:
        return None
    g = np.array([p.bar_high_ml if high_ml else p.bar for p in piece[::-1]])
    if np.any(g <= 0) or not np.all(np.diff(g) > 0):
        raise ValueError("Non-monotonic SPARC branch")
    grid = np.log10(g)
    if x[0] < grid[0] or x[-1] > grid[-1]:
        return None
    return np.interp(x, grid, [p.log_obs for p in piece[::-1]])


def select(curves, x, paired_ml=False):
    """Pick the outermost covering branch, without ranking observed speeds."""
    result = {}
    for galaxy, pieces in curves.items():
        choices = []
        for piece in pieces:
            obs = evaluate(piece, x)
            if obs is None:
                continue
            alt = evaluate(piece, x, True) if paired_ml else None
            if paired_ml and alt is None:
                continue
            choices.append((piece, obs, alt))
        if choices:
            piece, obs, alt = max(choices, key=lambda c: c[0][-1].radius)
            result[galaxy] = dict(source_indices=[piece[0].index, piece[-1].index],
                                  radial_bounds_kpc=[piece[0].radius, piece[-1].radius],
                                  covering_branches=len(choices), log_obs=obs.tolist(),
                                  log_obs_ml07=None if alt is None else alt.tolist())
    return result


def quantiles(x):
    return np.quantile(x, [.16, .50, .84], axis=0).tolist()


def statistics(chosen, reference):
    if not chosen:
        return dict(galaxies=0, residual_dex=None, outer_minus_inner_dex=None)
    residual = np.array([row["log_obs"] for row in chosen.values()]) - reference
    # Difference first, then summarize over galaxies. A multiplicative
    # distance or inclination correction to g_obs cancels within each curve.
    return dict(galaxies=len(chosen), residual_dex=quantiles(residual),
                outer_minus_inner_dex=quantiles(residual[:, 0]-residual[:, -1]))


def context(samples, lo, hi):
    x = targets(lo, hi)
    reference = empirical_log_g(10.**x)
    strict = select(samples["strict"], x)
    unique = {k: v for k, v in strict.items() if v["covering_branches"] == 1}
    inclusive = select(samples["inclusive"], x)
    paired = select(samples["paired"], x, True)
    change = None
    if paired:
        delta = np.array([p["log_obs_ml07"] for p in paired.values()]) - np.array(
            [p["log_obs"] for p in paired.values()])
        change = dict(at_samples=quantiles(delta), outer_minus_inner=quantiles(delta[:, 0]-delta[:, -1]))
    return dict(log_gbar=x.tolist(), empirical_log_g=reference.tolist(),
                strict=statistics(strict, reference), unique_branch=statistics(unique, reference),
                inclusive=statistics(inclusive, reference), common_ml05=statistics(paired, reference),
                paired_ml07_minus_ml05_dex=change, strict_rows=strict, paired_rows=paired)


def samples_for(points):
    return dict(strict=branches(points), inclusive=branches(points, inclusive=True),
                paired=branches(points, paired_ml=True))


def reference_grid(points, sources):
    samples = samples_for(points)
    return dict(inputs_sha256=INPUTS, source_references=sources, selected=len(points),
                strict_rows=sum(p.strict for p in points), ambiguous_rows=sum(not p.unique for p in points),
                radial_bounds_kpc=RANGE, percentiles=[16, 50, 84], sample_order="low to high gbar",
                local_context_only=True, intervals=[context(samples, 10.**float(lo), 10.**float(hi))
                                                   for lo, hi in pairwise(GRID)])


def model_offsets(profiles, observed):
    """Use one observed sample for both models and the full radial change."""
    if not observed["galaxies"]:
        return None
    centre = np.asarray(observed["residual_dex"][1])
    shift = observed["outer_minus_inner_dex"][1]
    result = {}
    for model in ("l", "q"):
        curve = profiles[model]
        result[model] = dict(
            fine_dex=(np.array(curve["fine_median_dex"]) - centre).tolist(),
            all_views_and_meshes_dex=(np.array(curve["view_and_mesh_range_dex"]) - centre).tolist(),
            outer_minus_inner_fine_dex=curve["outer_minus_inner_fine_median_dex"] - shift,
            outer_minus_inner_range_dex=(np.array(curve["outer_minus_inner_range_dex"]) - shift).tolist())
    return result


def offsets(profiles, observed):
    """Compare absolute residuals with a single local sample at all three points."""
    return {level: model_offsets(profiles[level], observed) for level in ("l12", "l13")}


def match_joint(joint, points, sources):
    """Use exact simulation brackets, independent of the illustrative grid."""
    result = dict(epoch=joint["epoch"], aexp=joint["aexp"], joint_status=joint["status"],
                  inputs_sha256=INPUTS, source_references=sources, local_context_only=True,
                  sample_order="low to high gbar", percentiles=[16, 50, 84], intervals=[])
    if joint["status"] != "matched_support":
        return result
    samples = samples_for(points)
    for i, interval in enumerate(joint["intervals"]):
        if not interval["no_coarse_cdm_enclosed"] or not interval["views"]:
            continue
        if any(interval["outer_apertures"][level]["l"]["coarse_cdm_count"] for level in ("l12", "l13")):
            raise ValueError("Coarse CDM inside a selected aperture")
        ref = context(samples, *interval["gbar_bounds_m_s2"])
        views = []
        for view in interval["views"]:
            g = np.array([s["gbar_m_s2"] for s in view["samples"]])
            if g.shape != (3,) or not np.allclose(g, 10.**np.asarray(ref["log_gbar"]), rtol=1.e-12, atol=0):
                raise ValueError("Different simulation and SPARC acceleration samples")
            if ref["strict"]["galaxies"]:
                diff = offsets(view["projected_residuals"], ref["strict"])
                for level, models in diff.items():
                    original = [s["q_minus_l_dex"][level]["fine_median"] for s in view["samples"]]
                    recovered = np.subtract(models["q"]["fine_dex"], models["l"]["fine_dex"])
                    np.testing.assert_allclose(recovered, original, rtol=0, atol=1.e-12)
                views.append(dict(inclination_deg=view["inclination_deg"], model_minus_local_median=diff))
        result["intervals"].append(dict(joint_index=i, reference=ref, views=views,
                                        status="covered" if views else "no_continuous_observed_branch"))
    if len(result["intervals"]) != joint["projected_intervals_without_enclosed_coarse_cdm"]:
        raise ValueError("Did not account for every uncontaminated G451 interval")
    return result


if __name__ == "__main__":
    if len(sys.argv) == 1:
        report = reference_grid(*read_points(Path.cwd()))
        output = "reference.json"
    elif sys.argv[1:] == ["--joint"]:
        report = match_joint(json.loads(Path("joint.json").read_text()), *read_points(Path.cwd()))
        output = "sparc.json"
    else:
        raise SystemExit("Use no arguments for the reference grid or --joint for verified G451 outputs.")
    with Path(output).open("x") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)
