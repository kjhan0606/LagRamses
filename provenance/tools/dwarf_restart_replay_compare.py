"""Compare one restored DMO coarse interval with the original trajectory."""
import argparse
import json
import math
import re
from pathlib import Path


MAIN = re.compile(r'Main step=\s*(\d+)\s+mcons=\s*(\S+)\s+econs=\s*(\S+)'
                  r'.*?epot=\s*(\S+)\s+ekin=\s*(\S+)')
FINE = re.compile(r'Fine step=.*?a=\s*(\S+)')


def row(log, step):
    hits = [m for m in MAIN.finditer(log) if int(m.group(1)) == step]
    if len(hits) != 1:
        raise ValueError(f'Expected one main step {step}, found {len(hits)}')
    m = hits[0]
    values = [float(v) for v in m.groups()[1:]]
    block = log[m.end():].split('Main step=', 1)[0]
    fine = FINE.search(block)
    if not fine or not all(map(math.isfinite, values)):
        raise ValueError('Missing or nonfinite diagnostic')
    epoch = float(fine.group(1))
    if not math.isfinite(epoch):
        raise ValueError('Nonfinite expansion factor')
    return dict(mass_error=values[0], energy_error=values[1],
                potential=values[2], kinetic=values[3], aexp=epoch)


def compare(checkpoint, reference, replay):
    checkpoint_step = int(checkpoint['coarse_step'])
    step = checkpoint_step + 1
    a, b = row(reference, step), row(replay, step)
    if max(abs(a['mass_error']), abs(b['mass_error'])) >= 1e-8:
        raise ValueError('Mass check failed')
    for key in ('potential', 'kinetic'):
        if not math.isclose(a[key], b[key], rel_tol=.01, abs_tol=0):
            raise ValueError('Energy mismatch in ' + key)
    if not (abs(a['aexp']-b['aexp']) <= 1.01e-4 and b['aexp'] > checkpoint['aexp']):
        raise ValueError('Expansion history mismatch')
    steps = [int(match.group(1)) for match in MAIN.finditer(replay)]
    if not steps or max(steps) != step or min(steps) < checkpoint_step:
        raise ValueError('Unexpected restored coarse steps')
    return dict(checkpoint_step=checkpoint_step, compared_step=step,
                reference=a, replay=b,
                scope='One printed coarse interval; no particle-by-particle or late-time convergence test.')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('reference', type=Path)
    parser.add_argument('replay', type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(json.loads(args.checkpoint.read_text()),
                             args.reference.read_text(), args.replay.read_text()),
                     indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
