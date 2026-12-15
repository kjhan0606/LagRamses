"""Test endpoint dynamics using the 1755254 raw exports and inventories."""
import json
from pathlib import Path
import re
import sys
import numpy as np
from rar_native_particles import epoch

parent = Path('/gpfs/kjhan/RAR_QUMOND/runs/qumond_fresh_1755163')
sys.path.insert(0, str(parent/'tests'))
from check_qumond_cosmo_step import records


def audit(name):
    root = parent/name
    tag = 'RAR_NATIVE_SINK_INVENTORY_V1'
    log = re.sub(tag+r'\s*', tag, (root/'run.log').read_text())
    pre, post, final = [records(log, tag+s, 13) for s in
                        ('before_creation','after_creation','after_feedback')]
    dt = records(log, 'RAR_QUMOND_EVOLVE_END_V1', 5)[:, 3]
    states, errors, motion = [], [], []
    for j in range(17):
        grid = np.loadtxt(root/f'composite_epoch_{j:05d}_leaf.tsv')
        assert len(grid) == 1016 and np.isfinite(grid).all()
        body, _, diag = epoch(root/f'sinks_epoch_{j:05d}.tsv', grid, 'physical_sink')
        expected = name == 'original/prior' or (name == 'seed' and j >= 6)
        assert len(body) == int(expected)
        states.append(body)
        errors.append(diag['force_gather_error'])
    for i, step in enumerate(dt):
        a, b, c = states[2*i:2*i+3]
        path = root/f'sink_step_{i:05d}.tsv'
        lines = [s for s in path.read_text().splitlines() if s.strip() and not s.startswith('#')]
        assert len(lines) == len(a) == len(b) == pre[i, 2]
        assert len(c) == final[i, 2]
        if len(c):
            mass, v = c[0, 3], c[0, 7:10]
            np.testing.assert_allclose([mass, *(mass*v), .5*mass*(v@v)], final[i, 8:13],
                                       rtol=2e-12, atol=1e-26)
        if not len(a):
            continue
        k = np.loadtxt(lines)
        assert k.shape == (26,) and np.isfinite(k).all()
        np.testing.assert_array_equal(k[:4], a[0, :4])
        np.testing.assert_array_equal(k[:4], b[0, :4])
        np.testing.assert_array_equal(k[:3], c[0, :3])
        np.testing.assert_allclose(k[4], step, atol=0, rtol=1e-13)
        x, v, g = a[0, 4:].reshape(3, 3)
        h = v+.5*step*g
        y = (x+step*h) % 1
        f = b[0, 10:13]
        end = h+.5*step*f
        residual = np.r_[k[5:]-np.r_[x,v,g,h,y,f,end], b[0, 4:10]-np.r_[y,h], c[0, 4:7]-y]
        assert max(abs(residual)) < 1e-13
        motion.append(float(max(abs(residual))))
        np.testing.assert_allclose(pre[i, 9:12], k[3]*end, rtol=1e-11, atol=1e-24)
    result = dict(steps_with_kick=len(motion), max_motion_error=max(motion, default=0.),
                  max_gather_error=max(errors), epochs=len(states))
    if name == 'seed':
        loss = pre[2, 7]-post[2, 7]
        kinetic = post[2, 12]-pre[2, 12]
        assert 0 < kinetic < loss
        result.update(gas_energy_removed=loss, kinetic_added=kinetic,
                      unresolved_energy=loss-kinetic, fraction_unresolved=1-kinetic/loss)
    return result


print(json.dumps({s:audit(s) for s in ('seed','original/prior','empty')}, indent=2, allow_nan=False))
