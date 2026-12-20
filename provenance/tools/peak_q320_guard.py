"""Authorize a zoom replay only on an unambiguous Slurm timeout."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

SITES = {
    'l_PP': ('1789313', 'rar-q14-to320', '91845fdcd8972e10a80d76be1a19c969cf8f7b46', 63),
    'q_PP': ('1790730', 'rar-qpp-q320', 'bef4d6ce61f190be113a4f08f130d8b6c11ff272', 127),
}


def eligible(directory, records, site='l_PP'):
    source, name, runner, _ = SITES[site]
    rows = records.strip().splitlines()
    if rows != [f'{source}|{name}|TIMEOUT|kjhan']:
        return False
    # A partial write needs inspection too. Check links even if broken.
    outputs = sorted(p.name for p in directory.glob('output_[0-9]*'))
    if outputs != ['output_00002'] or any(directory.glob('backup_*')):
        return False
    if any((directory/name).exists() or (directory/name).is_symlink()
           for name in ('COMPLETE', 'summary.json', 'full.sha256', 'artifacts.sha256')):
        return False
    return ((directory/'AUDITED').read_text().strip() == source and
            (directory/'revision.txt').read_text().strip() == runner and
            (directory/'output_00002'/'COMPLETE').read_text().strip() == '00002')


def test(site):
    source, job, runner, _ = SITES[site]
    with TemporaryDirectory(dir='.') as tmp:
        d = Path(tmp)
        (d/'output_00002').mkdir()
        (d/'output_00002'/'COMPLETE').write_text('00002\n')
        (d/'AUDITED').write_text(source+'\n')
        (d/'revision.txt').write_text(runner+'\n')
        ok = f'{source}|{job}|TIMEOUT|kjhan\n'
        assert eligible(d, ok, site)
        for other in SITES.keys() - {site}:
            assert not eligible(d, ok, other)
        assert not eligible(d, ok.replace(job, 'wrong'), site)
        for state in ('RUNNING', 'PENDING', 'FAILED', 'COMPLETED', 'NODE_FAIL',
                      'CANCELLED', 'OUT_OF_MEMORY', 'TIMEOUT+', ''):
            assert not eligible(d, ok.replace('TIMEOUT', state), site)
        for record in ('', ok+ok, ok.replace(source, '123'), ok.replace('kjhan', 'other')):
            assert not eligible(d, record, site)
        for name in ('output_00003', 'backup_00001', 'COMPLETE', 'summary.json', 'full.sha256'):
            (d/name).touch()
            assert not eligible(d, ok, site)
            (d/name).unlink()
        (d/'output_00003').symlink_to('missing')
        assert not eligible(d, ok, site)


def checkpoint(directory, site):
    mode = SITES[site][3]
    import h5py
    import numpy as np

    parent = json.loads((directory/'summary.json').read_text())
    file = directory/'output_00002'/'data_00002.h5'
    assert file.stat().st_size == parent['checkpoint']['bytes']
    with h5py.File(file, 'r') as f:
        h = f['header'].attrs
        assert h['nstep_coarse'].item() == h['qumond_source_generation'].item() == 160
        assert h['qumond_source_mode'].item() == mode and h['qumond_birth_level'].item() == 14
        assert h['ncpu'].item() == 16 and h['nlevelmax'].item() == 14
        np.testing.assert_allclose([h[k].item() for k in ('aexp','time')],
                                   [parent['aexp'], parent['time']], atol=1.e-11, rtol=0)
        assert parent['checkpoint_step'] == 160 and parent['max_residual'] <= 1.e-9
        assert min(parent['checkpoint']['minimum'][:2]) > 0
    print(json.dumps(dict(step=160, a=parent['aexp'], leaves=parent['checkpoint']['leaves'],
                          bytes=file.stat().st_size, source_mode=mode, site=site, rejection_tests='passed')))


if __name__ == '__main__':
    site = sys.argv[3] if len(sys.argv) == 4 else 'l_PP'
    if len(sys.argv) not in (3, 4) or site not in SITES:
        raise SystemExit('Expected test or timeout, a directory and optional site')
    if sys.argv[1] == 'test':
        for candidate in SITES:
            test(candidate)
        checkpoint(Path(sys.argv[2]), site)
    elif sys.argv[1] == 'timeout':
        if not eligible(Path(sys.argv[2]), Path('accounting.txt').read_text(), site):
            raise SystemExit('No clean scheduler timeout without output. Do not relaunch.')
    else:
        raise SystemExit('Unknown operation')
