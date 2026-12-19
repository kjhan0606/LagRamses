"""Issue a legacy empty-PIC receipt in a fresh restart directory.

The caller supplies a trusted manifest hash (archived independently or
captured by the same isolated job immediately after the old writer exits).
Only explicitly declared, exactly logged widths are accepted.
"""
import hashlib
import math
import os
from pathlib import Path
import subprocess
import sys
import h5py


def require(ok, what):
    if not ok:
        raise ValueError(what)


def digest(p):
    with p.open('rb') as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def issue(source, index, trusted, *, calibrated=False):
    root = Path(source).resolve(strict=True)
    manifest = root / ('artifacts.sha256' if calibrated else 'cloud_parent.sha256')
    require(digest(manifest) == trusted, 'untrusted manifest')
    number = f'{int(index):05d}'
    out = Path('output_' + number)
    data = out / f'data_{number}.h5'
    require(out.is_symlink() and out.resolve(strict=True) == root / out, 'wrong parent')
    covered = set()
    for item in ([manifest, root / 'inputs.sha256', root / 'full.sha256'] if calibrated else [manifest]):
        if item != manifest:
            require(item.name in covered, 'unbound child manifest')
        subprocess.run(['sha256sum', '--strict', '--status', '-c', item], cwd=root, check=True)
        covered.update(line[66:] for line in item.read_text().splitlines())
    require((out / 'COMPLETE').read_text().strip() == number, 'incomplete')
    with h5py.File(data, 'r') as f:
        hdr = f['header'].attrs
        require(not any('cloud' in key for key in hdr), 'cloud metadata present')
        mode, step, ranks, prev, gen, schema = (int(hdr[key].item()) for key in
            ('qumond_source_mode', 'nstep_coarse', 'ncpu', 'qumond_previous_step',
             'qumond_source_generation', 'qumond_sync_schema'))
        require(mode in (63, 127) and step == gen == prev + 1 and schema == 2, 'sync')
        require(ranks == int(os.environ['SLURM_NTASKS']), 'placement')
        for group, fields in [('particles', ('npart_total', 'nstar_tot')), ('sinks', ('nsink', 'nindsink'))]:
            for key in fields:
                require(f[group].attrs[key].item() == 0, key)
        a, t = (hdr[k].item() for k in ('aexp', 'time'))
        require(a > 0 and math.isfinite(a) and math.isfinite(t), 'clock')
    require({str(data), str(out / 'COMPLETE'), 'effective.nml', 'ramses_final3d', 'job.sbatch',
             *(f'rank_{i}.log' for i in range(ranks))} <= covered, 'manifest coverage')
    log = (root / 'rank_0.log').read_text().splitlines()
    require(any('Run completed' in line for line in log), 'writer failed')
    if calibrated:
        # The archived writer predates cloud.widths. Its pinned script assigns
        # both widths literally, and the writer log must confirm every record.
        require((mode, step, ranks) == (127, 8, 16), 'wrong calibrated checkpoint')
        declaration = ('export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.0001220703125 '
                       'RAR_NATIVE_SINK_CLOUD_WIDTH=0.0001220703125')
        require(declaration in (root / 'job.sbatch').read_text().splitlines(), 'width declaration')
        widths = [v.split('=')[1] for v in declaration.split()[1:]]
    else:
        require('cloud.widths' in covered, 'missing cloud widths')
        widths = (root / 'cloud.widths').read_text().split()
    require(len(widths) == 2, 'widths')
    for species, width in zip(('PARTICLE', 'SINK'), widths):
        expected = float(width)
        require(math.isfinite(expected) and expected > 0 and
                expected == float(os.environ[f'RAR_NATIVE_{species}_CLOUD_WIDTH']), species)
        records = [line.split() for line in log if f'RAR_NATIVE_{species}_MODEL_V1' in line]
        require(records and all(int(r[1]) == 0 and float(r[-1]) == expected for r in records), species)
    record = ' '.join(map(str, (mode, step, ranks, repr(float(a)), repr(float(t)), *widths, digest(data)))) + '\n'
    path = Path('verified_empty_cloud.txt')
    if path.exists():
        require(not path.is_symlink() and path.read_text() == record, 'stale receipt')
    else:
        with path.open('x') as receipt:
            receipt.write(record)


if __name__ == '__main__':
    issue(*sys.argv[1:])
