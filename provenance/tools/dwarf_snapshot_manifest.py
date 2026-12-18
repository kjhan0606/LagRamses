"""Resolve an exact parent snapshot entry in a sha256sum manifest."""
import argparse
import json
import re
from pathlib import Path


def verify(parent, snapshot):
    parent = parent.resolve(strict=True)
    if snapshot.is_symlink() or snapshot.parent.is_symlink():
        raise ValueError('Final snapshot must not use a symlink')
    snapshot = snapshot.resolve(strict=True)
    try:
        relative = snapshot.relative_to(parent)
    except ValueError as error:
        raise ValueError('Snapshot is outside the parent directory') from error
    if (len(relative.parts) != 2 or not re.fullmatch(r'output_[0-9]{5}', relative.parts[0])
            or relative.name != 'data_' + relative.parts[0][7:] + '.h5'):
        raise ValueError('Unexpected snapshot name')
    output = parent / relative.parts[0]
    data = output / relative.name
    if output.is_symlink() or data.is_symlink() or not (output/'COMPLETE').is_file():
        raise ValueError('Final snapshot must be complete and not symlinked')
    matches = []
    for line in (parent/'artifacts.sha256').read_text().splitlines():
        row = re.fullmatch(r'([0-9a-f]{64}) [ *](.+)', line)
        if not row:
            raise ValueError('Malformed artifact manifest')
        name = Path(row.group(2))
        candidate = name if name.is_absolute() else parent/name
        if candidate == snapshot:
            matches.append(row.group(1))
    if len(matches) != 1:
        raise ValueError('Expected exactly one snapshot entry in artifact manifest')
    return dict(parent=str(parent), snapshot=str(snapshot),
                relative_path=str(relative), sha256=matches[0],
                scope='Exact manifest path only. The caller must verify the manifest digest and final epoch.')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('parent', type=Path)
    parser.add_argument('snapshot', type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.parent,args.snapshot),indent=2,allow_nan=False))


if __name__ == '__main__':
    main()
