"""Exercise the production overlap command on original checkpoints and native restart logs."""
from contextlib import chdir
import json
from pathlib import Path
import re
import subprocess
import sys
from unittest.mock import patch

from zoom_resume import overlap
import zoom_rank_replay as replay


def verify(base):
    here = Path(__file__).resolve().parent
    q = base/'g451_step621_q_1804835'
    l = base/'g451_extend_l_1804770'
    l8 = base/'g451_l4_8_awQucDDa'
    l32 = base/'g451_direct32_twkJaQ0h'
    q16 = base/'g451_q4_16_h73MXTue'
    q64 = base/'g451_q4_64_4ZTDvKPM'
    fixed = base/'zoom_q_aout_1804858'
    report = {}
    for name, model, parent, number, child, n in (
        ('fixed_q2', 'q', fixed/'fresh', 1, fixed/'restart', 2),
        ('same_l8', 'l', l, 3, l8, 8), ('direct_l32', 'l', l, 3, l32, 32),
        ('same_q16', 'q', q, 4, q16, 16), ('direct_q64', 'q', q, 4, q64, 64)
    ):
        checkpoint = parent/f'output_{number:05d}/data_{number:05d}.h5'
        command = [sys.executable, '-sB', here/'zoom_resume.py', 'compare', model, parent, checkpoint]
        options = ['--reader-ranks', str(n)]
        if child == q64:
            options.extend(['--wide-reference', q16])
        measurement = json.loads(subprocess.check_output(command+options, cwd=child))
        assert measurement['reader_ranks'] == n
        assert measurement['writer_ranks'] == (2 if n == 2 else 8 if model == 'l' else 16)
        if measurement['writer_ranks'] == n:
            old = json.loads(subprocess.check_output(command, cwd=child))
            assert old == {k: v for k, v in measurement.items() if not k.endswith('_ranks')}
        report[name] = measurement
        print('verified', name, measurement['step'], flush=True)
    assert report['direct_q64']['replay']['ordinary_failed_components'] == [1, 2, 3]
    rejected = []

    def reject(name, model, parent, child, ranks, *, transform=None, control=None):
        k = 4 if model == 'q' else 3
        path = parent/f'output_{k:05d}/data_{k:05d}.h5'
        log = (child/'rank_0.log').read_text()
        if transform:
            changed = transform(log)
            assert changed != log
            log = changed
        with chdir(child):
            try:
                overlap(model, (parent/'rank_0.log').read_text(), log, path,
                        reader_ranks=ranks, wide_reference=control)
            except (AssertionError, ValueError):
                rejected.append(name)
                return
        raise AssertionError('Accepted '+name)

    reject('rank change without request', 'l', l, l32, None)
    reject('wrong reader', 'q', q, q64, 32)
    reject('wrong writer', 'l', l, l32, 32,
           transform=lambda t: re.sub(r'RAR_LCDM_REPARTITION_V1\s+8', 'RAR_LCDM_REPARTITION_V1 4', t))
    reject('missing particle exchange', 'l', l, l32, 32,
           transform=lambda t: t.replace('Particle redistribution done.', ''))
    reject('missing load balance', 'l', l, l32, 32,
           transform=lambda t: t.replace('Forcing load_balance after variable-ncpu restart', ''))
    reject('conflicting domains', 'q', q, q64, 64,
           transform=lambda t: t+'\nHDF5: streaming restore with saved Hilbert ownership\n')
    reject('ordinary cancellation without independent sums', 'q', q, q64, 64)
    reject('wrong reference layout', 'q', q, q64, 64, control=q64)
    reject('wrong time', 'q', q, q64, 64, control=q16,
           transform=lambda t: re.sub(r'(RAR_QUMOND_RESTART_CLOCK_V1\s+\d+\s+)\S+', r'\g<1>1.0', t))
    reject('wrong gas mass', 'q', q, q64, 64, control=q16,
           transform=lambda t: re.sub(r'(before_native_return\s+621\s+\S+\s+19\s+)\S+', r'\g<1>0.8', t))
    original = replay.wide_sum

    def perturbed(root, ranks, step):
        values = original(root, ranks, step)
        if ranks == 64:
            values[1] *= 1.000001
        return values

    with patch.object(replay, 'wide_sum', perturbed):
        reject('changed high precision momentum', 'q', q, q64, 64, control=q16)
    assert len(set(rejected)) == len(rejected) == 11
    report['rejected'] = rejected
    return report


if __name__ == '__main__':
    assert not sys.flags.optimize
    result = verify(Path(sys.argv[1]))
    Path('comparison.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
