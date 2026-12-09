#!/usr/bin/env python3
"""Compare the compiled production inverse CDF to high-precision arithmetic."""
from decimal import Decimal, localcontext
import math
import shutil
import subprocess
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'patch' / 'cuRamses' / 'sidm_angular.f90'
DRIVER = Path(__file__).with_suffix('.f90')


def main():
    compiler = shutil.which('gfortran')
    if compiler is None:
        raise SystemExit('gfortran is required for the SIDM angular precision test')
    with tempfile.TemporaryDirectory(prefix='sidm-angular-precision-') as temporary:
        executable = Path(temporary) / 'test'
        subprocess.run([compiler, '-O2', '-std=f2008', '-Wall', '-Wextra',
                        '-ffpe-trap=invalid,zero,overflow',
                        str(SOURCE), str(DRIVER), '-o', str(executable)], check=True)
        stdout = subprocess.run([str(executable)], check=True, text=True,
                                capture_output=True).stdout
    samples = []
    with localcontext() as ctx:
        ctx.prec = 120
        for line in stdout.splitlines():
            i, j, eps, uniform, value = line.split()
            eps, uniform, value = map(float, (eps, uniform, value))
            if not all(math.isfinite(x) for x in (eps, uniform, value)):
                raise AssertionError('nonfinite production angular output')
            e = Decimal.from_float(eps)
            u = Decimal.from_float(uniform)
            exact = 1 - 2*e*(1-u)/(e+2*u)
            error = abs(Decimal.from_float(value)-exact)
            if error > Decimal('4e-15') or not -1 <= value <= 1:
                raise AssertionError(f'case={i} point={j} eps2={eps} error={error}')
            samples.append((int(i), int(j), eps, uniform, value, float(error)))
    if len(samples) != 132 or len({(x[0], x[1]) for x in samples}) != 132:
        raise AssertionError('angular precision fixture coverage')
    for i in range(1, 12):
        values = [x[4] for x in samples if x[0] == i]
        if any(a > b for a, b in zip(values, values[1:])):
            raise AssertionError(f'nonmonotone inverse CDF at case={i}')
    print(f'Angular inverse CDF: {len(samples)} points, '
          f'maximum absolute cosine error {max(x[5] for x in samples):.3e}')


if __name__ == '__main__':
    main()
