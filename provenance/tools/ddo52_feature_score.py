"""Freeze DDO 52 primary predictions and compare their curvature with the released circular speeds."""
import argparse
from collections import Counter
import csv
from hashlib import sha256 as digest_bytes
import json
import math
from itertools import product
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from ddo154_compare_baryon_sources import verify_product
from ddo154_feature_uncertainty import correlation_sigma_bounds
from ddo52_fixed_field import AZIMUTH_SELECTIONS, PRIMARY, REDUCTIONS
from ngc2403_cpu512_radial_holdout import sha256
from ngc2403_radial_contrast import contrast_weights


ARCHIVE_SHA256 = "d4c456c65801f65742a6c5b2b377cbd7c05b30db1acca75523554d0b98ce2285"
MEMBER = "finalrot/ddo52_onlinetab.txt"
HALO_COLUMNS = {"nfw_plus_baryons": "primary_contrast_dex", "dc14_plus_baryons": "dc14_primary_contrast_dex"}
OFFSETS = set(product((-.15, 0., .15), (-.11, 0., .11)))
AZIMUTH_TABLE = "primary_azimuthal_sensitivity.csv"
REFERENCE_INCLINATION_DEG = 55.1  # Geometry of the fixed DDO 52 baryonic maps.


def optional_contrast(value):
    if value == "":
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Unexpected nonfinite predicted contrast")
    return result


def freeze_azimuth_table(path, nominal):
    expected = set(product(REDUCTIONS, AZIMUTH_SELECTIONS, ("newtonian", "qumond", *HALO_COLUMNS)))
    seen = set()
    rows = []
    with path.open() as stream:
        for row in csv.DictReader(stream):
            weighting, selection, model = (row[key] for key in ("weighting", "selection", "model"))
            key = weighting, selection, model
            if key not in expected or key in seen:
                raise ValueError("Unexpected or duplicate azimuthal selection")
            seen.add(key)
            measured = optional_contrast(row["contrast_dex"])
            full = nominal[weighting, model]
            if selection == "full_ring" and measured != full:
                raise ValueError("Full-ring values disagree across prediction tables")
            rows.append(dict(weighting=weighting, selection=selection, model=model, contrast_dex=measured,
                             offset_from_full_ring_dex=measured-full if measured is not None and full is not None else None))
    if seen != expected:
        raise ValueError("Incomplete azimuthal prediction grid")
    return rows



def inclination_half_range_at_midpoint(gap_dex):
    """Return the symmetric per-ring angle bound that reaches half the model gap."""
    # With projected speeds held fixed, the largest contrast shift is
    # 2 log10(sin(i_high) / sin(i_low)). The two endpoint weights sum to -1.
    inclination = math.radians(REFERENCE_INCLINATION_DEG)
    log_ratio = math.log(10) * gap_dex / 4
    half_range = math.atan(math.tan(inclination) * math.tanh(log_ratio / 2))
    if inclination + half_range > math.pi / 2:
        # The upper inclination saturates at edge-on.
        half_range = inclination - math.asin(math.exp(-log_ratio))
    return math.degrees(half_range)


def freeze(run):
    markers = {"FIELD_CHECKS_COMPLETE": "FIELD_CHECKS_COMPLETE", "COMPLETE": "FIELD_PREDICTIONS_COMPLETE"}
    if not any((run / name).is_file() and (run / name).read_text().strip() == expected
               for name, expected in markers.items()):
        raise ValueError("The DDO 52 field comparison must finish before freezing predictions")
    manifest = {}
    for line in (run / "results.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        manifest[name] = digest
    inputs = ("predicted_features.csv", "halo_sensitivity.csv", "analysis_revision.txt", "binary_revision.txt")
    for name in inputs:
        verify_product(run, name, manifest)

    nominal = {}
    with (run / "predicted_features.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["primary"] != "True":
                continue
            angles = tuple(float(row[col]) for col in ("left_arcsec", "centre_arcsec", "right_arcsec"))
            key = row["weighting"], row["model"]
            if angles != PRIMARY or key in nominal:
                raise ValueError("Unexpected or duplicate primary feature")
            nominal[key] = optional_contrast(row["contrast_dex"])
    if set(nominal) != set(product(REDUCTIONS, ("newtonian", "qumond", *HALO_COLUMNS))):
        raise ValueError("Incomplete nominal model comparison")

    cases = []
    seen = set()
    with (run / "halo_sensitivity.csv").open() as stream:
        for row in csv.DictReader(stream):
            ds, dc = float(row["stellar_offset_dex"]), float(row["concentration_offset_dex"])
            weighting = row["weighting"]
            key = weighting, ds, dc
            if key in seen:
                raise ValueError("Duplicate halo realization")
            seen.add(key)
            q = nominal[weighting, "qumond"]
            for model, column in HALO_COLUMNS.items():
                h = optional_contrast(row[column])
                if ds == dc == 0 and h != nominal[weighting, model]:
                    raise ValueError("Nominal feature and halo scenario disagree")
                gap = None if q is None or h is None else abs(q - h)
                cases.append(dict(weighting=weighting, halo_model=model, stellar_offset_dex=ds,
                                  concentration_offset_dex=dc, qumond_dex=q, halo_dex=h, gap_dex=gap,
                                  equal_fractional_speed_error_at_midpoint=(
                                      math.tanh(math.log(10) * gap / 8) if gap is not None else None),
                                  independent_inclination_half_range_at_midpoint_deg=(
                                      inclination_half_range_at_midpoint(gap) if gap is not None else None)))
    if seen != {(w, ds, dc) for w in REDUCTIONS for ds, dc in OFFSETS}:
        raise ValueError("Incomplete halo sensitivity grid")
    report = dict(target="DDO 52", primary_arcsec=list(PRIMARY), primary_map="natural",
                primary_halo="nfw_plus_baryons", archive_sha256=ARCHIVE_SHA256,
                inclination_reference_deg=REFERENCE_INCLINATION_DEG,
                analysis_revision=(run / "analysis_revision.txt").read_text().strip(),
                binary_revision=(run / "binary_revision.txt").read_text().strip(),
                inputs_sha256={name: manifest[name] for name in inputs}, cases=cases)
    if AZIMUTH_TABLE in manifest:
        verify_product(run, AZIMUTH_TABLE, manifest)
        report["azimuthal_sensitivity"] = freeze_azimuth_table(run / AZIMUTH_TABLE, nominal)
        report["inputs_sha256"][AZIMUTH_TABLE] = manifest[AZIMUTH_TABLE]
    return report


def observed_rings(lines, include_rotation=False):
    selected = {}
    columns = (6, 7, 2) if include_rotation else (6, 7)
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith(b"#"):
            continue
        cells = line.split()
        radius = float(cells[0])
        if radius in PRIMARY:
            if radius in selected or len(cells) != 12:
                raise ValueError("Malformed or duplicate primary ring")
            selected[radius] = tuple(float(cells[k]) for k in columns)
    if set(selected) != set(PRIMARY):
        raise ValueError("Missing primary rings in the Iorio release")
    return np.array([selected[r] for r in PRIMARY]).T


def speed_contrast(speed, weights):
    # Both a shared speed scale and the term linear in log R cancel.
    return float(2 * weights @ (np.log10(speed) - np.log10(speed[1])))


def observed_contrast(speed, error):
    if not np.isfinite(speed).all() or np.any(speed <= 0):
        return {"contrast_dex": None, "uncertainty_status": "undefined circular speed"}
    _, (weights,) = contrast_weights(np.log10(PRIMARY), 1)
    c = speed_contrast(speed, weights)
    if not np.isfinite(error).all() or np.any(error < 0):
        return {"contrast_dex": c, "uncertainty_status": "missing or invalid marginal error"}
    contributions = 2 / np.log(10) * abs(weights) * error / speed
    box = []
    for direction in (-1, 1):
        corner = speed + direction * np.sign(weights) * error
        # Positive velocities can approach zero, giving an open infinite bound.
        box.append(speed_contrast(corner, weights) if np.all(corner > 0) else None)
    return dict(contrast_dex=c, uncertainty_status="reported marginals", ringwise_box_dex=box,
                diagonal_sigma_dex=float(np.linalg.norm(contributions)),
                all_correlations_sigma_bounds_dex=correlation_sigma_bounds(contributions))


def covariance_requirements(signed, distance):
    """Sharp pairwise projections of the feasible set sigma_C <= distance, at first order."""
    a = np.asarray(signed,float)
    if a.shape!=(3,) or not np.isfinite(a).all() or not 0<=distance<math.inf:
        raise ValueError("Invalid signed contributions or midpoint distance")
    lower,upper = correlation_sigma_bounds(abs(a))
    result = dict(target_sigma_dex=float(distance),minimum_sigma_dex=lower)
    if lower>distance:
        return dict(result,status="unattainable")
    # R = f I + (1-f) S with arbitrary correlation matrix S.
    # Minimize a.T R a at fixed f, then invert for the largest admissible f.
    diagonal = float(a@a)
    fraction = 1. if distance**2>=diagonal or np.count_nonzero(a)<=1 else (
        (distance**2-lower**2)/(diagonal-lower**2))
    pairs = []
    for i,j,k in ((0,1,2),(0,2,1),(1,2,0)):
        # Combine two signed vectors. The third can point directly against
        # their sum. Other correlations vary freely for each pair separately.
        row = dict(radii_arcsec=[PRIMARY[i],PRIMARY[j]])
        if a[i]==0 or a[j]==0:
            row.update(status="undefined zero marginal")
        else:
            lo,hi = -1.,1.
            if distance<upper:
                u,v,w = abs(a[i]),abs(a[j]),abs(a[k])
                small = max(abs(u-v),w-distance)
                large = min(u+v,w+distance)
                def rho(length):
                    return float(np.clip((length**2-u**2-v**2)/(2*a[i]*a[j]),-1.,1.))
                lo,hi = sorted((rho(small),rho(large)))
            row.update(status="projected",minimum=lo,maximum=hi)
        pairs.append(row)
    return dict(result,status="attainable",pairwise_projections=pairs,
                max_common_independent_variance_fraction=float(fraction))


def midpoint_sensitivity(speed, error, case):
    """Post-score distance to a tie. Vary circular speeds at fixed radii and fixed models."""
    v,e = np.asarray(speed,float),np.asarray(error,float)
    q,h = case["qumond_dex"],case["halo_dex"]
    if (v.shape!=(3,) or e.shape!=(3,) or not np.isfinite([v,e]).all() or np.any(v<=0)
            or np.any(e<0) or q is None or h is None):
        return dict(status="unavailable")
    if q==h:
        return dict(status="identical predictions")
    _,(w,) = contrast_weights(np.log10(PRIMARY),1)
    delta = .5*(q+h)-speed_contrast(v,w)
    if delta==0:
        return dict(status="central tie")
    shift = v*np.expm1(np.log(10)*delta/(2*w))
    if not np.isfinite(shift).all() or np.any(v+shift<=0):
        return dict(status="unresolved numerical range")
    result = dict(status="outside reported box",shift_to_midpoint_dex=delta,
                  one_ring_shift_kms=shift.tolist(),one_ring_reaches_tie=(abs(shift)<=e).tolist(),
                  equal_fractional_error_at_tie=math.tanh(math.log(10)*abs(delta)/4),
                  inclination_half_range_at_tie_deg=inclination_half_range_at_midpoint(2*abs(delta)))
    result["first_order_covariance"] = covariance_requirements(2*w*e/(np.log(10)*v),abs(delta))
    # A common fractional speed error cancels. Its variance cannot exceed
    # the smallest fractional variance if the remaining errors are independent.
    fractional = e/v
    residual = np.sqrt(fractional**2-fractional.min()**2)
    result["common_calibration_independent_remainder"] = dict(
        max_fractional_sigma=float(fractional.min()),
        minimum_sigma_dex=float(2*np.linalg.norm(w*residual)/np.log(10)))
    sign = np.sign(delta)
    corner = sign*np.sign(w)*e
    def reaches(scale):
        if np.any(v+scale*corner<=0):
            return True  # monotonic limit approaches the target before a speed vanishes
        change = 2*np.dot(w,np.log1p(scale*corner/v))/np.log(10)
        return sign*change>=abs(delta)
    if reaches(1.):
        lo,hi = 0.,1.
        for _ in range(52):
            mid = (lo+hi)/2
            if reaches(mid):
                hi = mid
            else:
                lo = mid
        result.update(status="tie inside reported box",reported_error_scale_at_tie=hi,
                      simultaneous_shift_kms=(hi*corner).tolist())
    return result


def compare(observed, case):
    q, h, c = case["qumond_dex"], case["halo_dex"], observed["contrast_dex"]
    if any(v is None for v in (q, h, c)):
        return dict(box_ordering="unavailable")
    midpoint = (q + h) / 2
    box = observed.get("ringwise_box_dex")
    status = "unavailable"
    inside = None
    if box is not None:
        lo = -math.inf if box[0] is None else box[0]
        hi = math.inf if box[1] is None else box[1]
        inside = {"qumond": lo <= q <= hi, "halo": lo <= h <= hi}
    if q == h:
        status = "identical predictions"
    elif box is not None:
        if lo > midpoint:
            status = "qumond closer" if q > h else "halo closer"
        elif hi < midpoint:
            status = "qumond closer" if q < h else "halo closer"
        else:
            status = "ordering unresolved"
    return dict(observed_minus_qumond_dex=c-q, observed_minus_halo_dex=c-h,
                absolute_error_qumond_minus_halo_dex=abs(c-q)-abs(c-h), midpoint_dex=midpoint,
                predictions_inside_ringwise_box=inside, box_ordering=status)


def independent_map_orderings(observed, cases):
    qumond_by_map = {case["weighting"]: case["qumond_dex"] for case in cases}
    result = {}
    for model in HALO_COLUMNS:
        orderings = Counter(
            compare(observed, {"qumond_dex": q, "halo_dex": halo["halo_dex"]})["box_ordering"]
            for q, halo in product(qumond_by_map.values(), cases)
            if halo["halo_model"] == model
        )
        result[model] = dict(sorted(orderings.items()))
    return result


def frozen_digest(path, payload):
    digest = digest_bytes(payload).hexdigest()
    receipt = path.with_suffix(".sha256")
    if not receipt.is_file() or receipt.read_text().strip() != f"{digest}  {path.name}":
        raise ValueError(f"Frozen prediction does not match the recorded checksum at {receipt}")
    return digest


def write_frozen(path, report):
    receipt = path.with_suffix(".sha256")
    if receipt.exists():
        raise FileExistsError(receipt)
    payload = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    with path.open("xb") as stream:
        stream.write(payload)
    with receipt.open("x") as stream:
        stream.write(f"{digest_bytes(payload).hexdigest()}  {path.name}\n")


def score(frozen, archive, *, pressure=False):
    payload = frozen.read_bytes()
    registered_digest = frozen_digest(frozen, payload)
    comparison = json.loads(payload)
    if (comparison["target"] != "DDO 52" or comparison["primary_arcsec"] != list(PRIMARY)
            or comparison["primary_map"] != "natural" or comparison["primary_halo"] != "nfw_plus_baryons"
            or comparison["archive_sha256"] != ARCHIVE_SHA256 or sha256(archive) != ARCHIVE_SHA256):
        raise ValueError("Unexpected prediction target, ring selection or observation release")
    expected = {(w, model, ds, dc) for w, model in product(REDUCTIONS, HALO_COLUMNS) for ds, dc in OFFSETS}
    cases = comparison["cases"]
    if len(cases) != len(expected) or {
        (r["weighting"], r["halo_model"], r["stellar_offset_dex"], r["concentration_offset_dex"])
        for r in cases
    } != expected:
        raise ValueError("Missing or duplicate case in frozen prediction grid")
    with ZipFile(archive) as data, data.open(MEMBER) as stream:
        measurements = observed_rings(stream, include_rotation=pressure)
    speed, error = measurements[:2]
    observed = observed_contrast(speed, error)
    rows = [dict(**case, **compare(observed, case)) for case in cases]
    primary, = [row for row in rows if row["weighting"] == comparison["primary_map"]
                and row["halo_model"] == comparison["primary_halo"]
                and row["stellar_offset_dex"] == row["concentration_offset_dex"] == 0]
    across_offsets = {}
    for weighting, model in product(REDUCTIONS, HALO_COLUMNS):
        subset = [r for r in rows if (r["weighting"], r["halo_model"]) == (weighting, model)]
        ordering = sorted({r["box_ordering"] for r in subset})
        across_offsets.setdefault(weighting, {})[model] = ordering
    report = dict(frozen_sha256=registered_digest, archive_sha256=ARCHIVE_SHA256, primary_arcsec=list(PRIMARY),
                circular_speed_km_s=[float(v) if np.isfinite(v) else None for v in speed],
                marginal_error_km_s=[float(e) if np.isfinite(e) else None for e in error], observation=observed,
                primary=primary, orderings_across_halo_offsets=across_offsets,
                post_score_primary_sensitivity=midpoint_sensitivity(speed,error,primary),
                ordering_counts_across_independent_maps=independent_map_orderings(observed, cases),
                sensitivity=rows)
    if pressure:
        rotation = measurements[2]
        # The difference of central contrasts measures the published pressure
        # correction. Both curves share velocities, so no independent-error sum.
        raw = corrected_minus_raw = None
        if np.isfinite(rotation).all() and np.all(rotation > 0):
            _, (weights,) = contrast_weights(np.log10(PRIMARY), 1)
            raw = speed_contrast(rotation, weights)
            if observed["contrast_dex"] is not None:
                corrected_minus_raw = observed["contrast_dex"] - raw
        report["pressure_correction"] = dict(rotation_contrast_dex=raw,
                                             circular_minus_rotation_contrast_dex=corrected_minus_raw)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    freezing = commands.add_parser("freeze", help="Read completed field products and write the prospective predictions")
    freezing.add_argument("run", type=Path)
    scoring = commands.add_parser("score", help="Open the three registered circular velocities and evaluate predictions")
    scoring.add_argument("frozen", type=Path)
    scoring.add_argument("archive", type=Path)
    scoring.add_argument("--pressure", action="store_true",
                         help="Also measure the shift from fitted rotation to corrected circular speed at the same rings")
    for cmd in (freezing, scoring):
        cmd.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.action == "freeze":
        write_frozen(args.output, freeze(args.run))
    else:
        report = score(args.frozen, args.archive, pressure=args.pressure)
        with args.output.open("x") as stream:
            stream.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
