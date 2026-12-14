"""Score one recovered curvature at a time on held-out DDO 52 mock seeds."""
import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

MODELS = ('qumond', 'nfw_plus_baryons', 'local_vector')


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
    return dict(total=n, counts={k: counts[k] for k in ('correct','wrong','both','neither','failed')},
                wrong_fraction=counts['wrong']/n, abstention_fraction=(n-called)/n,
                wrong_given_called=counts['wrong']/called if called else None,
                coverage_given_usable=(counts['both']+counts['correct'])/usable if usable else None)


def evaluate(calibration, test):
    if not calibration or not test:
        raise ValueError('Require separate calibration and test seeds')
    seeds, hashes = set(), set()
    values = {m: [] for m in MODELS}
    config = None
    for report in calibration+test:
        common = report['common'].copy()
        seed, digest = common.pop('seed'), common.pop('noise_sha256')
        if seed in seeds or digest in hashes:
            raise ValueError('Repeated seed or noise realization')
        seeds.add(seed)
        hashes.add(digest)
        models = report['models']
        forces = {m: models[m]['force_dex'] for m in MODELS}
        if not all(map(math.isfinite, forces.values())):
            raise ValueError('Invalid injected curvature')
        if config is None:
            config = (common, forces)
        if config != (common, forces):
            raise ValueError('Settings or force predictions changed across seeds')
        for m in MODELS:
            value = models[m]['estimated_pressure_dex']
            if (models[m]['status'] == 'complete') != (value is not None):
                raise ValueError('Inconsistent pressure recovery status')
            if value is not None and not math.isfinite(value):
                raise ValueError('Nonfinite recovered curvature')
            values[m].append(value)
    split = len(calibration)
    bands = {m: interval(forces[m], values[m][:split]) for m in MODELS}
    pairs = {}
    for control in MODELS[1:]:
        pairs[control] = {}
        for own, other in [('qumond',control),(control,'qumond')]:
            pairs[control][own] = score(values[own][split:], bands[own]['bounds_dex'],
                                        bands[other]['bounds_dex'])
    return dict(settings=common, force_dex=forces, nominal_coverage=0.9,
                intervals=bands, qumond_vs=pairs)


def from_manifest(path):
    # Keys designate preassigned noise seeds. Never skip a missing job silently.
    groups = json.loads(path.read_text())
    reports = {'calibration': [], 'test': []}
    if set(groups) != set(reports):
        raise ValueError('Expected calibration and test groups')
    provenance = []
    revisions = set()
    for group in reports:
        for seed, directory in groups[group]:
            root = path.parent/directory
            if (root/'FAILED').exists() or (root/'COMPLETE').read_text().strip() != 'DDO52_FIELD_PAIR_COMPLETE':
                raise ValueError(f'Incomplete job at {root}')
            hashes = {name: digest for digest, name in
                      (line.split() for line in (root/'artifacts.sha256').read_text().splitlines())}
            for name in ('revision.txt','recovery.json'):
                if hashlib.sha256((root/name).read_bytes()).hexdigest() != hashes[name]:
                    raise ValueError(f'Checksum mismatch for {root/name}')
            revisions.add((root/'revision.txt').read_text().strip())
            report = json.loads((root/'recovery.json').read_text())
            if report['common']['seed'] != seed:
                raise ValueError('Seed differs from preassigned split')
            provenance.append([group, seed, hashes['recovery.json']])
            reports[group].append(report)
    if len(revisions) != 1:
        raise ValueError('Require one source revision')
    return dict(revision=revisions.pop(), inputs=provenance, **evaluate(**reports))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path)
    print(json.dumps(from_manifest(parser.parse_args().manifest), indent=2, allow_nan=False))
