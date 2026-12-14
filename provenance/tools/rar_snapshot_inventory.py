"""Inventory RAR output metadata only, excluding source trees copied into jobs."""
import argparse
import csv
import os
from pathlib import Path
import re
from collections import Counter

FLAGS = ('cosmo','hydro','pic','poisson','use_mond','cooling','metal','star','sink','rt')


def setting(body, name):
    values = re.findall(r'\b'+name+r'\s*=\s*\.?([tf])(?:rue|alse)?\.?(?=\s|,|/|$)', body, re.I)
    return values[-1].upper() if values else '?'


def inventory(root):
    for parent, dirs, files in os.walk(root):
        dirs[:] = sorted(x for x in dirs if x not in {'source','.git'})
        folder = Path(parent)
        if not re.fullmatch(r'output_[0-9]{5}', folder.name):
            continue
        dirs.clear()
        index = folder.name[-5:]
        info = folder/f'info_{index}.txt'
        namelist = folder/'namelist.txt'
        body = re.sub('!.*','',namelist.read_text(errors='replace')) if namelist.is_file() else ''
        metadata = {}
        if info.is_file():
            with info.open(errors='replace') as stream:
                for line in stream:
                    key,_,value = line.partition('=')
                    if key.strip() in ('aexp','levelmin','levelmax','nstep_coarse'):
                        metadata[key.strip()] = value.strip()
        yield dict(path=str(folder.relative_to(root)), complete='COMPLETE' in files,
                   hdf5=f'data_{index}.h5' in files,
                   hydro_descriptor='hydro_file_descriptor.txt' in files,
                   **{k:metadata.get(k,'') for k in ('aexp','levelmin','levelmax','nstep_coarse')},
                   **{key:setting(body,key) for key in FLAGS})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    rows = list(inventory(args.root.resolve(strict=True)))
    with args.output.open('x',newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows), Counter((r['cosmo'],r['hydro'],r['pic'],r['hdf5']) for r in rows))
