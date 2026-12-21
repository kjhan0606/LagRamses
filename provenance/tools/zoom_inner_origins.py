"""Follow z=0 disc-aperture particle IDs back through the collisionless zoom parent."""
import csv
import json
from itertools import combinations
from pathlib import Path
import sys

import h5py
import numpy as np

from zoom_aperture_counts import read_targets


def snapshots(path, wanted):
    epochs = []
    for i, expected_a in enumerate((.2, .5, 1.), start=1):
        filename = path.parent.parent / f"output_{i:05}/data_{i:05}.h5"
        xyz = np.full((len(wanted), 3), np.nan)
        with h5py.File(filename) as f:
            hdr = f["header"].attrs
            a, length, h0 = [float(np.asarray(hdr[k]).item()) for k in ("aexp","boxlen_ini","h0")]
            np.testing.assert_allclose([a,length,h0], [expected_a,25,67.36], rtol=1e-7)
            p = f["particles"]
            assert len(p["identity"]) == 256**3
            for start in range(0, len(p["identity"]), 262144):
                sl = slice(start,start+262144)
                ids = p["identity"][sl]
                ix = np.searchsorted(wanted,ids)
                keep = (ix < len(wanted)) & (wanted[np.minimum(ix,len(wanted)-1)] == ids)
                if not np.any(keep):
                    continue
                ix = ix[keep]
                assert np.unique(ix).size==ix.size and np.all(np.isnan(xyz[ix]))
                assert np.all(p["mass"][sl][keep] == 1./256**3)
                xyz[ix] = np.column_stack([p[f"x_{j}"][sl][keep] for j in (1,2,3)])
        assert np.all((xyz>=0)&(xyz<1))
        epochs.append((a,length*1e5/h0,xyz))
    return epochs


def separation(xyz):
    if len(xyz)<2:
        return None
    i,j=np.triu_indices(len(xyz),1)
    delta=xyz[i]-xyz[j]
    delta-=np.rint(delta)
    return float(np.median(np.linalg.norm(delta,axis=1)))


def save(path, rows):
    with path.open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(out):
    targets=read_targets()
    wanted=np.unique(np.concatenate([t["trace"] for t in targets]))
    epochs=snapshots(Path(json.loads(Path("summary.json").read_text())["parent"]),wanted)
    with (out/"ring_counts.csv").open() as stream:
        refs={}
        for row in csv.DictReader(stream):
            key=int(row["group"]),row["center"]
            r=float(row["radius_kpc"])
            if key not in refs or r>refs[key][0]:
                refs[key]=r,int(row["parent_enclosed"])
    membership, overlap, history=[],[],[]
    for group in sorted({t["group"] for t in targets}):
        ts=[t for t in targets if t["group"]==group]
        assert len(ts)==5
        ids=np.sort(ts[0]["trace"])
        index=np.searchsorted(wanted,ids)
        masks={}
        for t in ts:
            np.testing.assert_array_equal(np.sort(t["trace"]),ids)
            center=t["center"]["center_method"]
            r,n=refs[group,center]
            _,box,xyz=epochs[-1]
            delta=xyz[index]-t["pos"]
            delta-=np.rint(delta)
            mask=np.linalg.norm(delta,axis=1)*box<=r
            assert mask.sum()==n
            masks[center]=mask
        union=np.logical_or.reduce(list(masks.values()))
        common=np.logical_and.reduce(list(masks.values()))
        jaccard=[(a&b).sum()/(a|b).sum() for a,b in combinations(masks.values(),2)]
        overlap.append(dict(group=group,radius_kpc=r,inside_all=common.sum(),
                            inside_any=union.sum(),min_pair_jaccard=min(jaccard),
                            max_pair_jaccard=max(jaccard)))
        for k in np.flatnonzero(union):
            membership.append(dict(group=group,parent_id=ids[k],
                                   **{name:int(mask[k]) for name,mask in masks.items()}))
        for name,mask in {**masks,"intersection":common,"union":union}.items():
            for a,length,xyz in epochs:
                dist=separation(xyz[index[mask]])
                history.append(dict(group=group,selection=name,z=round(1/a-1),
                                    n=mask.sum(),median_pair_comoving_kpc=None if dist is None else length*dist,
                                    median_pair_proper_kpc=None if dist is None else a*length*dist))
    save(out/"membership.csv",membership)
    save(out/"overlap.csv",overlap)
    save(out/"history.csv",history)


if __name__=="__main__":
    run(Path(sys.argv[1]))
