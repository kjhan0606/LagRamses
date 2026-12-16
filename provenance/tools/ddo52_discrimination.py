"""Score one recovered curvature at a time on held-out DDO 52 mock seeds."""
import argparse
import hashlib
import json
import math
import re
import statistics
from collections import Counter
from pathlib import Path

MODELS = ('qumond', 'nfw_plus_baryons', 'local_vector')
DEVELOPMENT_SEEDS = {521501, 1746289}
WINDOWS = [[9*i, 9*(i+s), 9*(i+2*s)] for s in (4, 5) for i in range(1, 13-2*s)]


def check_seed(seed):
    if type(seed) is not int or seed < 0:
        raise ValueError("Expected a nonnegative integer noise seed")
    if seed in DEVELOPMENT_SEEDS:
        raise ValueError("Development seed excluded from calibration and test")


def interval(force, values):
    errors = sorted(abs(x-force) for x in values if x is not None)
    n = len(errors)
    rank = (9*(n+1)+9)//10  # ceil(0.9*(n+1)), one-based
    # Null bounds denote the whole real line, never an empty prediction set.
    bounds = None
    if rank <= n:
        radius = errors[rank-1]
        bounds = [force-radius, force+radius]
    return dict(usable=n, failed=len(values)-n, rank=rank, bounds_dex=bounds)


def accepts(bounds, value):
    return bounds is None or bounds[0] <= value <= bounds[1]


def binomial_bounds(events, total):
    """Pointwise exact 95% limits conditional on a fixed calibrated rule."""
    if total == 0:
        return None
    from scipy.stats import binomtest
    return list(binomtest(events,total).proportion_ci(.95,method="exact"))


def score(values, own, other):
    counts = Counter()
    for value in values:
        if value is None:
            counts['failed'] += 1
            continue
        hits = accepts(own, value), accepts(other, value)
        counts[{(True, False): 'correct', (False, True): 'wrong',
                (True, True): 'both', (False, False): 'neither'}[hits]] += 1
    n = len(values)
    usable = n-counts['failed']
    called = counts['correct']+counts['wrong']
    limits = dict(wrong_fraction=binomial_bounds(counts['wrong'],n),
                  abstention_fraction=binomial_bounds(n-called,n),
                  wrong_given_called=binomial_bounds(counts['wrong'],called),
                  coverage_given_usable=binomial_bounds(counts['both']+counts['correct'],usable))
    return dict(pointwise_95=limits, total=n, counts={k: counts[k] for k in ('correct','wrong','both','neither','failed')},
                wrong_fraction=counts['wrong']/n, abstention_fraction=(n-called)/n,
                wrong_given_called=counts['wrong']/called if called else None,
                coverage_given_usable=(counts['both']+counts['correct'])/usable if usable else None)


def null_rates(test):
    """Count one event per seed at the nominal force gap, including failed fits."""
    threshold = 0.054
    expected = WINDOWS
    fixed = searched = failed = 0
    for report in test:
        row = report["models"]["smooth_null"]
        if not math.isfinite(row["force_dex"]) or abs(row["force_dex"]) > 1e-12:
            raise ValueError("Invalid smooth null")
        value = row["estimated_pressure_dex"]
        if row["status"] != "complete":
            if value is not None or "null_scan" in row:
                raise ValueError("Inconsistent null failure")
            failed += 1
            continue
        scan = row["null_scan"]
        if [r["arcsec"] for r in scan] != expected or not all(math.isfinite(r["dex"]) for r in scan):
            raise ValueError("Unexpected null search")
        if not math.isclose(scan[3]["dex"], value, rel_tol=0, abs_tol=1e-12):
            raise ValueError("Null primary mismatch")
        fixed += abs(value) >= threshold
        searched += max(abs(r["dex"]) for r in scan) >= threshold
    n = len(test)
    usable = n - failed

    def rates(count):
        return dict(events=count, fraction=count/n, pointwise_95=binomial_bounds(count,n),
                    given_usable=count/usable if usable else None,
                    given_usable_95=binomial_bounds(count,usable))

    return dict(threshold_dex=threshold, total=n, failed=failed, windows_arcsec=expected,
                primary=rates(fixed), any_window=rates(searched))


def window_values(scan, primary):
    if [r["arcsec"] for r in scan] != WINDOWS:
        raise ValueError("Changed radial search")
    values = tuple(r["dex"] for r in scan)
    if not all(map(math.isfinite,values)) or not math.isclose(values[3],primary,abs_tol=1e-12,rel_tol=0):
        raise ValueError("Invalid curvature or inconsistent primary")
    return values


def strongest(values):
    """Avoid an arbitrary location for zero signal or tied absolute extrema."""
    peak = max(map(abs, values))
    hits = [i for i,x in enumerate(values) if peak-abs(x) <= 1e-12]
    return hits[0] if peak > 1e-12 and len(hits) == 1 else None


def fidelity(target, trials):
    """Score the fixed injected extremum separately from a free search."""
    i = strongest(target)
    valid = [row for row in trials if row is not None]
    n = len(trials)
    result = dict(injected_dex=target, total=n, failed=n-len(valid), target_window=None)
    if i is None:
        return result
    errors = [row[i]-target[i] for row in valid]
    labels = Counter()
    for row in valid:
        j = strongest(row)
        if j is None:
            labels["ambiguous"] += 1
        elif WINDOWS[i][1] != WINDOWS[j][1]:
            labels["displaced"] += 1
        elif row[j]*target[i] <= 0:
            labels["opposite_sign"] += 1
        elif j != i:
            labels["same_centre_other_width"] += 1
        else:
            labels["same_window_and_sign"] += 1
    hits = labels["same_window_and_sign"]
    result.update(target_window=WINDOWS[i],
                  fixed_bias_dex=statistics.mean(errors) if valid else None,
                  fixed_rmse_dex=math.sqrt(statistics.mean(e*e for e in errors)) if valid else None,
                  fixed_correct_sign=sum(row[i]*target[i]>0 for row in valid),
                  search_counts=dict(labels), match_fraction=hits/n,
                  match_pointwise_95=binomial_bounds(hits,n))
    return result


def scan_scores(calibration, test, changes):
    results = {}
    samples = {}
    for model in MODELS:
        def read(group):
            target = None
            recovered = []
            for report in group:
                row = report["models"][model]
                truth = window_values(row["injected_scan"],row["force_dex"])
                if target is not None and truth != target:
                    raise ValueError("Changed injected windows across seeds")
                target = truth
                if row["status"] == "complete":
                    recovered.append(window_values(row["recovered_scan"],row["estimated_pressure_dex"]))
                elif "recovered_scan" in row:
                    raise ValueError("Window scan on failed fit")
                else:
                    recovered.append(None)
            return target, recovered

        baseline, _ = read(calibration)
        target, values = read(test)
        if "weighting" not in (changes or {}) and any(abs(a-b)>1e-12 for a,b in zip(baseline,target,strict=True)):
            raise ValueError("Kinematics changed the injected force scan")
        samples[model] = target, values
        results[model] = fidelity(target,values)

    def gap(a,b):
        return None if a is None or b is None else tuple(x-y for x,y in zip(a,b,strict=True))

    paired = {}
    q, qrows = samples["qumond"]
    for model in MODELS[1:]:
        control, rows = samples[model]
        paired[model] = fidelity(gap(q,control),[gap(a,b) for a,b in zip(qrows,rows,strict=True)])
    return dict(windows_arcsec=WINDOWS, individual=results, paired_qumond_minus=paired)


def four_way_bands(calibration, bands):
    """Calibrate the smooth null and find any QUMOND-only measurement interval."""
    labels = (*MODELS, "smooth_null")
    null_values = []
    for report in calibration:
        row = report["models"]["smooth_null"]
        value = row["estimated_pressure_dex"]
        if not math.isfinite(row["force_dex"]) or abs(row["force_dex"]) > 1e-12:
            raise ValueError("Invalid calibration null")
        if (row["status"] == "complete") != (value is not None) or (value is not None and not math.isfinite(value)):
            raise ValueError("Inconsistent calibration null recovery")
        null_values.append(value)
    intervals = {**bands, "smooth_null": interval(0., null_values)}
    unavailable = [m for m in labels if intervals[m]["bounds_dex"] is None]

    # All endpoints are inclusive. Membership is constant between adjacent endpoints.
    possible = None
    if not unavailable:
        edges = sorted({x for m in labels for x in intervals[m]["bounds_dex"]})
        probes = edges + [(a+b)/2 for a,b in zip(edges,edges[1:])]
        possible = any([m for m in labels if accepts(intervals[m]["bounds_dex"], value)] == ["qumond"]
                       for value in probes)
    return intervals, unavailable, possible


def unique_qumond(calibration, test, bands):
    """One full-ring measurement must reject all three controls for a QUMOND-only call."""
    labels = (*MODELS, "smooth_null")
    intervals, unavailable, possible = four_way_bands(calibration, bands)

    def decide(value):
        if value is None:
            return "failed"
        if unavailable:
            return "uncalibrated"
        hits = [m for m in labels if accepts(intervals[m]["bounds_dex"], value)]
        if len(hits) == 1:
            return hits[0]
        return "multiple" if hits else "none"

    def rate(n):
        return dict(events=n, total=len(test), fraction=n/len(test), pointwise_95=binomial_bounds(n,len(test)))

    outcomes = {m: Counter() for m in labels}
    any_false = complete_controls = clean_recovery = at_risk = 0
    for report in test:
        calls = {m: decide(report["models"][m]["estimated_pressure_dex"]) for m in labels}
        for m, call in calls.items():
            outcomes[m][call] += 1
        # All injections for a given seed share the same noise. Count the union once.
        false = any(calls[m] == "qumond" for m in labels[1:])
        complete = all(calls[m] != "failed" for m in labels[1:])
        any_false += false
        at_risk += bool(unavailable) or false or not complete
        complete_controls += complete
        clean_recovery += calls["qumond"] == "qumond" and complete and not false
    categories = (*labels, "multiple", "none", "failed", "uncalibrated")
    matrix = {m: {key: counts[key] for key in categories} for m, counts in outcomes.items()}
    return dict(qumond_only_possible=possible, smooth_null_interval=intervals["smooth_null"], unavailable_bands=unavailable,
                counts_by_injection=matrix, qumond_only_by_injection={m: rate(matrix[m]["qumond"]) for m in labels},
                any_false_qumond=rate(any_false), incomplete_controls=len(test)-complete_controls,
                any_false_or_incomplete_or_uncalibrated=rate(at_risk),
                paired_clean_recovery=rate(clean_recovery))


def evaluate(calibration, test, *, changes=None):
    population = []
    for report in calibration+test:
        models = report['models']
        sample = {}
        for m in MODELS:
            value = models[m]['estimated_pressure_dex']
            if (models[m]['status'] == 'complete') != (value is not None):
                raise ValueError('Inconsistent pressure recovery status')
            sample[m] = (models[m]['force_dex'], value)
        population.append((report['common'], sample))
    result = assess(population, len(calibration), 'force_dex', changes)
    scans = [r["models"][m] for r in calibration+test for m in MODELS]
    if any("injected_scan" in row or "recovered_scan" in row for row in scans):
        if not all("injected_scan" in row for row in scans):
            raise ValueError("Mixed scan configurations")
        result["feature_recovery"] = scan_scores(calibration,test,changes)
    flags = ["smooth_null" in r["models"] for r in calibration+test]
    if any(flags):
        if not all(flags):
            raise ValueError("Mixed null configurations")
        result["smooth_null"] = null_rates(test)
        result["unique_qumond"] = unique_qumond(calibration, test, result["intervals"])
    return result


def assess(population, split, target, changes=None):
    if not 0 < split < len(population):
        raise ValueError('Require separate calibration and test seeds')
    seeds, hashes = set(), set()
    values = {m: [] for m in MODELS}
    configs = {}
    for index, (settings, models) in enumerate(population):
        common = settings.copy()
        seed, digest = common.pop('seed'), common.pop('noise_sha256')
        check_seed(seed)
        if not isinstance(digest,str) or not re.fullmatch("[0-9a-f]{64}",digest):
            raise ValueError("Expected a lowercase SHA-256 noise digest")
        if seed in seeds or digest in hashes:
            raise ValueError('Repeated seed or noise realization')
        seeds.add(seed)
        hashes.add(digest)
        predictions = {m: models[m][0] for m in MODELS}
        if not all(map(math.isfinite, predictions.values())):
            raise ValueError('Invalid injected curvature')
        group = "test" if index >= split else "calibration"
        if configs.setdefault(group, (common, predictions)) != (common, predictions):
            raise ValueError('Settings or predictions changed across seeds')
        for m in MODELS:
            value = models[m][1]
            if value is not None and not math.isfinite(value):
                raise ValueError('Nonfinite recovered curvature')
            values[m].append(value)
    common, predictions = configs["calibration"]
    held, held_predictions = configs["test"]
    if changes is None:
        if configs["test"] != configs["calibration"]:
            raise ValueError("Undeclared change across splits")
    else:
        if (not isinstance(changes,dict) or not changes
                or not set(changes) <= {"weighting","radial_kms","response","cutoff_arcsec"}
                or any(key not in common or common[key]==value for key,value in changes.items())
                or held != {**common,**changes}):
            raise ValueError("Expected exactly the declared held-out settings")
        if target == "force_dex" and "weighting" not in changes and predictions != held_predictions:
            raise ValueError("Kinematic changes cannot change the force target")
    bands = {m: interval(predictions[m], values[m][:split]) for m in MODELS}
    pairs = {}
    for control in MODELS[1:]:
        pairs[control] = {}
        for own, other in [('qumond',control),(control,'qumond')]:
            pairs[control][own] = score(values[own][split:], bands[own]['bounds_dex'],
                                        bands[other]['bounds_dex'])
    return dict(settings=common, **{target: predictions}, nominal_coverage=0.9,
                held_settings=held, held_predictions=held_predictions,
                exchangeable_design=changes is None,
                intervals=bands, qumond_vs=pairs)


def side_statistics(pairs):
    """Complete pairs only, with the same seeds for all variance terms."""
    valid = [(x, y) for x, y in pairs if x is not None and y is not None]
    n = len(valid)
    result = dict(usable=n, failed=len(pairs)-n, covariance_dex2=None,
                  independent_variance_dex2=None, difference_variance_dex2=None)
    if n >= 2:
        x, y = zip(*valid)
        result.update(covariance_dex2=statistics.covariance(x, y),
                      independent_variance_dex2=statistics.variance(x)+statistics.variance(y),
                      difference_variance_dex2=statistics.variance([a-b for a,b in valid]))
    return result


def sector_scores(calibration, test, *, changes=None):
    """Score positive minus negative streaming curvature in a single mock."""
    sides = ('positive_major_axis', 'negative_major_axis')
    results = {}
    for method in ('masked_dex', 'window_dex'):
        samples = {m: [] for m in MODELS}
        predictions = {}
        population = []
        for index, report in enumerate(calibration + test):
            models = {}
            for m in MODELS:
                data = report['models'][m]
                truth = tuple(data[s]['streaming_dex'] for s in sides)
                if not all(map(math.isfinite, truth)) or predictions.setdefault((m, changes is not None and index>=len(calibration)), truth) != truth:
                    raise ValueError('Sector streaming predictions changed across seeds')
                pair = tuple(data[s][method] for s in sides)
                if any(x is not None and not math.isfinite(x) for x in pair):
                    raise ValueError('Nonfinite sector recovery')
                samples[m].append(pair)
                value = None if None in pair else pair[0]-pair[1]
                models[m] = (truth[0]-truth[1], value)
            population.append((report['common'], models))
        split = len(calibration)
        result = assess(population, split, 'streaming_difference_dex', changes)
        result['calibration_scatter'] = {m: side_statistics(samples[m][:split]) for m in MODELS}
        results[method] = result
    return results


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key {key}")
        result[key] = value
    return result


def from_manifest(path, *, sectors=False, plan=None, calibration_only=False):
    filename = "sectors.json" if sectors else "recovery.json"
    # Keys designate preassigned noise seeds. Never skip a missing job silently.
    manifest = path.read_bytes()
    groups = json.loads(manifest, object_pairs_hook=unique_keys)
    changes = groups.pop("held_changes", None)
    reports = {'calibration': [], 'test': []}
    if set(groups) != set(reports):
        raise ValueError('Expected calibration and test groups')
    assigned = set()
    for group in reports:
        for seed, directory in groups[group]:
            check_seed(seed)
            if seed in assigned:
                raise ValueError("Repeated seed in manifest")
            assigned.add(seed)
    if calibration_only and (sectors or plan is None or groups["test"] or changes is not None):
        raise ValueError("Calibration-only mode requires the frozen full-ring plan and no test paths")
    plan_digest = None
    if plan is not None:
        raw = plan.read_bytes()
        plan_digest = hashlib.sha256(raw).hexdigest()
        frozen = json.loads(raw,object_pairs_hook=unique_keys)
        if set(frozen) - {"revision","settings","calibration","test","held_changes","smooth_null"}:
            raise ValueError("Unknown frozen plan key")
        if "smooth_null" in frozen and type(frozen["smooth_null"]) is not bool:
            raise ValueError("Invalid smooth null flag")
        for group in reports:
            for seed in frozen[group]:
                check_seed(seed)
            if (not calibration_only or group == "calibration") and frozen[group] != [seed for seed,_ in groups[group]]:
                raise ValueError("Seed assignments differ from frozen plan")
        if frozen.get("held_changes") != changes:
            raise ValueError("Held changes differ from frozen plan")
    provenance = []
    revisions = set()
    for group in reports:
        for seed, directory in groups[group]:
            root = path.parent/directory
            if (root/'FAILED').exists() or (root/'COMPLETE').read_text().strip() != 'DDO52_FIELD_PAIR_COMPLETE':
                raise ValueError(f'Incomplete job at {root}')
            hashes = {name: digest for digest, name in
                      (line.split() for line in (root/'artifacts.sha256').read_text().splitlines())}
            for name in ('revision.txt',filename):
                if hashlib.sha256((root/name).read_bytes()).hexdigest() != hashes[name]:
                    raise ValueError(f'Checksum mismatch for {root/name}')
            revisions.add((root/'revision.txt').read_text().strip())
            report = json.loads((root/filename).read_text(), object_pairs_hook=unique_keys)
            if plan is not None:
                settings = report["common"].copy()
                settings.pop("seed")
                settings.pop("noise_sha256")
                expected = frozen["settings"].copy()
                if group == "test" and changes:
                    expected.update(changes)
                if "smooth_null" in frozen:
                    # Sector summaries omit the null, so verify the full-ring artifact too.
                    full = report
                    if sectors:
                        data = (root/"recovery.json").read_bytes()
                        if hashlib.sha256(data).hexdigest() != hashes["recovery.json"]:
                            raise ValueError("Invalid full-ring digest")
                        full = json.loads(data,object_pairs_hook=unique_keys)
                        if full["common"] != report["common"]:
                            raise ValueError("Unmatched sector and full-ring settings")
                    if ("smooth_null" in full["models"]) != frozen["smooth_null"]:
                        raise ValueError("Smooth control differs from frozen plan")
                if settings != expected or revisions != {frozen["revision"]}:
                    raise ValueError("Job configuration differs from frozen plan")
            if report['common']['seed'] != seed:
                raise ValueError('Seed differs from preassigned split')
            provenance.append([group, seed, hashes[filename]])
            reports[group].append(report)
    if len(revisions) != 1:
        raise ValueError('Require one source revision')
    if calibration_only:
        calibration = reports["calibration"]
        noise = [row["common"]["noise_sha256"] for row in calibration]
        if len(set(noise)) != len(noise) or not all(re.fullmatch("[0-9a-f]{64}",x) for x in noise):
            raise ValueError("Repeated or invalid noise digest")
        bands, predictions = {}, {}
        for m in MODELS:
            data = [report["models"][m] for report in calibration]
            predicted = {row["force_dex"] for row in data}
            if len(predicted) != 1 or not all(map(math.isfinite,predicted)):
                raise ValueError("Invalid or changing predicted force curvature")
            predicted, = predicted
            values = [row["estimated_pressure_dex"] for row in data]
            for row, value in zip(data, values, strict=True):
                if (row["status"] == "complete") != (value is not None) or (value is not None and not math.isfinite(value)):
                    raise ValueError("Inconsistent pressure recovery status")
            predictions[m] = predicted
            bands[m] = interval(predicted,values)
        intervals, unavailable, possible = four_way_bands(calibration,bands)
        scores = dict(calibration_seeds=len(noise), force_dex=predictions, intervals=intervals,
                      unavailable_bands=unavailable, qumond_only_possible=possible)
    else:
        scores = sector_scores(**reports,changes=changes) if sectors else evaluate(**reports,changes=changes)
    return dict(revision=revisions.pop(), inputs=provenance, plan_sha256=plan_digest,
                manifest_sha256=hashlib.sha256(manifest).hexdigest(), **scores)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('--sectors', action='store_true', help='Score signed streaming asymmetry')
    parser.add_argument("--plan", type=Path, help="Frozen assignments and job settings before fitting")
    parser.add_argument("--calibration-only", action="store_true")
    args = parser.parse_args()
    print(json.dumps(from_manifest(args.manifest, sectors=args.sectors, plan=args.plan,
                                  calibration_only=args.calibration_only), indent=2, allow_nan=False))
