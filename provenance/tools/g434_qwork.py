"""Classify a diagnostic replay. Never certify an aborted integration."""
import json
from pathlib import Path
import sys
import numpy as np


def parse(line):
    fields = line.split()
    if len(fields) != 39 or fields[0] != 'G434_QWORK_V1':
        raise ValueError(line)
    step, level, rank, count, old, flux, kick, cell, other = map(int, fields[1:10])
    a = np.array(fields[10:], dtype=float)
    assert np.isfinite(a).all() and count >= max(old, flux, kick) >= 0
    assert min(old, flux, kick) >= 0 and np.all((a[1:4] >= 0) & (a[1:4] < 1))
    q, pre, post, h = a[11:16], a[16:21], a[21:26], a[26:29]
    assert min(q[0], pre[0]) > 0 and pre[0] == post[0]
    impulse = q[0]*h
    native = (pre[1:4] + 0.5*impulse) @ impulse / pre[0]
    work = (q[1:4] + 0.5*impulse) @ h
    scale = max(abs(pre[4]), abs(post[4]), abs(q[4]))
    energy = [u[4] - 0.5*(u[1:4] @ u[1:4])/u[0] for u in (q, pre, post)]
    np.testing.assert_allclose(a[5:8], energy, atol=1e-12*scale, rtol=0)
    np.testing.assert_allclose(a[9], energy[1]+work-native, atol=1e-12*scale, rtol=0)
    assert (flux > 0) == (a[6] <= 0) and (kick > 0) == (a[8] <= 0)
    assert a[10] <= 1e-10 and a[0] > 0
    return dict(step=step, level=level, rank=rank, leaves=count, bad=[old, flux, kick],
                cell=cell, post_min_cell=other, dt=a[0], xyz=a[1:4].tolist(), tracer=a[4],
                internal=a[5:8].tolist(), post_min=a[8], passive=a[9], error=a[10],
                old=q.tolist(), transported=pre.tolist(), committed=post.tolist(),
                half_dt_force=h.tolist(), native_work=native, passive_work=work)


def main():
    rows = {}
    for r in range(16):
        for line in Path(f'rank_{r}.log').read_text().splitlines():
            if not line.startswith('G434_QWORK_V1'):
                continue
            row = parse(line)
            key = (row['step'], row['level'], row['rank'])
            assert key not in rows and row['rank'] == r+1
            rows[key] = row
    if not rows:
        raise ValueError('No thermal measurements')
    # Preserve the evidence even if the event differs or MPI abort cuts off a rank.
    alerts = [row for row in rows.values() if any(row['bad'])]
    report = dict(records=len(rows), alerts=alerts, accepted_for_science=False,
                  application_exit=int(sys.argv[1]))
    Path('observed.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    if not alerts:
        raise ValueError('Original event was not reproduced')
    event, = alerts
    assert (event['step'], event['level'], event['rank']) == (279, 12, 2)
    assert event['bad'] == [0, 1, 1] and event['cell'] == event['post_min_cell']
    assert event['internal'][0] > 0
    assert all(abs(r['dt']-.085) < 1e-12 for r in rows.values())
    assert all((s, 12, 2) in rows for s in range(276, 280))
    assert abs(event['internal'][2]+3.174e-14) < 5.1e-18
    state = np.asarray(event['committed'])
    np.testing.assert_allclose(state[0], .2981, atol=.000051, rtol=0)
    np.testing.assert_allclose(state[1:4]/state[0], [-5.74e-6, -5.10e-6, -9.82e-6], atol=5.1e-9, rtol=0)
    text = Path('rank_1.log').read_text()
    assert 'nonpositive raw evolving gas internal energy' in text and int(sys.argv[1]) != 0
    print('Transported leaf already nonpositive on the replay before the first gravity kick.')


if __name__ == '__main__':
    main()
