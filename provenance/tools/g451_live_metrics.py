"""Record the relative residuals actually reached on each AMR level."""
from pathlib import Path
import json
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g451_live_audit import test


def convergence(folder):
    deck = (folder / 'effective.nml').read_text()
    tolerance = re.findall(r'(?m)^ epsilon=(\S+)$', deck)
    assert len(tolerance) == 1
    text = (folder / 'rank_0.log').read_text()
    values = re.findall(r'==> Level=\s*(\d+) Step=\s*(\d+) Error=\s*(\S+)', text)
    solves = [dict(level=int(level), iterations=int(n), residual=float(v)) for level, n, v in values]
    assert [s['level'] for s in solves] == [4, 4, 4]
    return dict(tolerance=float(tolerance[0].replace('d', 'e')), solves=solves)


if __name__ == '__main__':
    assert sys.argv[1] in ('l', 'q') and not sys.flags.optimize
    data = test(Path.cwd(), sys.argv[1])
    if sys.argv[1] == 'l':
        data['convergence'] = {arm: convergence(Path(arm)) for arm in ('reference', 'doubled')}
    print(json.dumps(data, indent=2, allow_nan=False))
