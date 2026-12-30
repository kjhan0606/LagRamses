"""Compare the text header with the HDF5 species in G451 restart controls."""
import json
from pathlib import Path

import h5py
import numpy as np


def counts(folder):
    number = folder.name.split('_')[1]
    assert (folder / "COMPLETE").read_text().strip() == number
    summary = (folder / f"header_{number}.txt").read_text().splitlines()
    names = ('total', 'dm', 'stars', 'sinks', 'clouds')
    labels = ('particles', 'dark matter particles', 'star particles',
              'sink particles', 'cloud particles (including sinks)')
    assert [s.strip() for s in summary[:10:2]] == ["Total number of " + s for s in labels]
    header = dict(zip(names, (int(v) for v in summary[1:10:2]), strict=True))
    with h5py.File(folder / f"data_{number}.h5", "r") as f:
        group = f['particles']
        n = int(group.attrs['npart_total'].item())
        nsink = int(f['sinks'].attrs['nsink'].item())
        tags = group['ptypep']
        assert tags.size == n
        tally = np.zeros(3, dtype=np.int64)
        for i in range(0, n, 1 << 20):
            block = tags[i:i + (1 << 20)].reshape(-1)
            assert np.all((block >= 0) & (block <= 2))
            tally += np.bincount(block, minlength=3)
        dm, stars, clouds = map(int, tally)
        assert n == dm + stars + clouds and stars == int(group.attrs['nstar_tot'].item())
        ranks = int(f['header'].attrs['ncpu'].item())
        step = int(f['header'].attrs['nstep_coarse'].item())
    actual = dict(zip(names, (n, dm, stars, nsink, clouds), strict=True))
    return dict(ranks=ranks, step=step, header=header, hdf5=actual, match=header == actual)


if __name__ == "__main__":
    runs = {arm: counts(Path(arm) / 'output_00002') for arm in ('reference', 'doubled')}
    assert all(r['match'] for r in runs.values())
    assert runs['reference']['hdf5'] == runs['doubled']['hdf5']
    assert runs['doubled']['ranks'] == 2 * runs['reference']['ranks']
    print(json.dumps(runs, indent=2))
