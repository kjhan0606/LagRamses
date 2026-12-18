"""Inspect a timed-out DMO parent without changing or restarting it."""
import argparse
import hashlib
import json
import re
from pathlib import Path

from rar_dwarf_checkpoint import validate


OUTPUT = re.compile(r'output_([0-9]{5})\Z')
ERROR = re.compile(r'error:|fatal:|aborting|failed to converge|did not converge|nan/inf detected|segmentation fault|mpi_abort', re.I)


def check_log(path, job):
    timeout = re.compile(r'^slurmstepd[^:]*: error: \*\*\* (?:STEP|JOB) '
                         + re.escape(job) + r'(?:\.[0-9]+)? ON [^ ]+ CANCELLED AT .+ DUE TO TIME LIMIT \*\*\*$', re.I)
    matched = 0
    with path.open(errors='replace') as stream:
        for line in stream:
            value = line.strip()
            if timeout.fullmatch(value):
                matched += 1
            elif ERROR.search(value):
                raise ValueError('Unexpected error in parent log: ' + value[:300])
    if matched != 1:
        raise ValueError(f'Expected exactly one time-limit message, got {matched}')


def select(parent, allow_symlink=False):
    entries = []
    for path in parent.iterdir():
        match = OUTPUT.fullmatch(path.name)
        if match and path.is_dir() and (allow_symlink or not path.is_symlink()):
            entries.append((int(match.group(1)), path))
    if not entries:
        raise ValueError('No new checkpoint directory')
    number, directory = max(entries)
    data = directory / f'data_{number:05d}.h5'
    info = directory / f'info_{number:05d}.txt'
    if not ((directory / 'COMPLETE').is_file() and data.is_file() and info.is_file()
            and data.stat().st_size > 0 and info.stat().st_size > 0):
        raise ValueError('Newest checkpoint is incomplete')
    if not allow_symlink and (data.is_symlink() or info.is_symlink()):
        raise ValueError('New checkpoint files must not be symlinks')
    return number, data, info


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('parent', type=Path)
    parser.add_argument('job', choices=('1756863', '1774170'))
    parser.add_argument('--fixture', action='store_true')
    args = parser.parse_args()
    if args.fixture != (args.job == '1756863'):
        raise ValueError('Fixture and production modes cannot be mixed')
    check_log(args.parent / 'run.log', args.job)
    number, data, info = select(args.parent)
    if args.fixture and number != 3:
        raise ValueError('Fixture checkpoint changed')
    result = validate(data, expected_ranks=32 if args.fixture else 24)
    if not (result['aexp'] < 1 and result['output_counter'] == number + 1
            and result['schedule_counter'] == 1):
        raise ValueError('Unexpected epoch or output counters')
    if not args.fixture:
        previous = json.loads((args.parent / 'checkpoint.json').read_text())
        if not (result['aexp'] > previous['aexp'] and result['coarse_step'] > previous['coarse_step']):
            raise ValueError('No advance beyond the input checkpoint')
    result.update(parent_job=args.job, checkpoint_number=number,
                  data_path=str(data), info_path=str(info),
                  data_sha256=sha256(data), info_sha256=sha256(info),
                  restart_validated=False,
                  scope='Checkpoint inventory only; one-step restart and solver checks remain required.')
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
