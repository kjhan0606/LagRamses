"""Track fixed positions through the mesh and gravity ledgers of run 1805007."""
import csv
import hashlib
from pathlib import Path
import sys

import numpy as np


def thermal(row, after=False):
    start = 13 if after else 9
    return row[start+3] - np.dot(row[start:start+3], row[start:start+3])/(2*row[4])


def history(folder, corners):
    hashes = {}
    def read(path):
        hashes[path] = hashlib.sha256(path.read_bytes()).hexdigest()
        return np.loadtxt(path)
    rows = []
    for step in range(26):
        # Publication 0 starts the first update. From update 2 onward the
        # preceding source refresh is the last publication at that time.
        pub = 0 if step == 0 else 2*step+1
        mesh = read(folder / f"composite_epoch_{pub:05d}_rank00002_leaf.tsv")
        kicks = read(folder / f"gravity_kicks_{step:05d}_rank00002.tsv")
        for corner in corners:
            point = (np.array([int(corner[k]) for k in "xyz"])+0.5)/64
            # Half-open leaf bounds give one owner of an exact boundary.
            lo = mesh[:,2:5] - mesh[:,5:6]/2
            inside = np.all((point >= lo) & (point < lo+mesh[:,5:6]), axis=1)
            leaf, = mesh[inside]
            cell, level = leaf[:2].astype(int)
            local = kicks[(kicks[:,1]==cell) & (kicks[:,2]==level)]
            first, = local[local[:,0]==0]
            np.testing.assert_allclose(first[3],leaf[6],rtol=1.e-12,atol=0)
            np.testing.assert_allclose(first[6:9],leaf[10:13],rtol=1.e-12,atol=0)
            end = local[local[:,0]==1]
            assert len(end)==int(step<25)
            e = thermal(first)
            np.testing.assert_allclose(e,thermal(first,after=True),rtol=0,atol=3.e-17)
            if step==25:
                np.testing.assert_allclose(e,float(corner["final"]),rtol=0,atol=1.e-16)
            if len(end):
                np.testing.assert_allclose(thermal(end[0]),thermal(end[0],after=True),rtol=0,atol=3.e-17)
            rows.append(dict(update=step+1,corner=corner["cell"],ends_negative=int(float(corner["final"])<0),
                             native_cell=cell,level=level,rho=first[4],post_transport=e,
                             endpoint=thermal(end[0],after=True) if len(end) else None))
    Path("inputs.sha256").write_text("".join(f"{h}  {p}\n" for p,h in hashes.items()))
    return rows


if __name__=="__main__":
    with Path(sys.argv[2]).open() as stream:
        corners = list(csv.DictReader(stream))
    assert len(corners)==8
    result=history(Path(sys.argv[1]),corners)
    writer=csv.DictWriter(sys.stdout,fieldnames=list(result[0]))
    writer.writeheader()
    writer.writerows(result)
