"""Accumulate the z=0 m11q mass profile over the four FIRE-2 chunks."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, ".")
from probe import PARTS, RUN, match
from census import Snapshot, read_host

# Wetzel et al., Table 1, rounded z=0 values.
GRID = np.r_[np.arange(1,5001)/100., 174.]
LABELS = {0:"gas", 1:"dm", 2:"coarse", 4:"star"}


def main():
    expected = json.loads(Path("metadata.json").read_text())
    pins = {}
    with open("probe.tsv") as f:
        for url,tag,size,*_ in csv.reader(f,delimiter="\t",quoting=csv.QUOTE_NONE):
            assert pins.setdefault(url,(tag,int(size))) == (tag,int(size))
    h = float(expected["common"]["HubbleParam"])
    box = expected["common"]["BoxSize"]/h
    a = expected["common"]["Time"]
    total = np.array(expected["common"]["NumPart_Total"])
    counts = np.zeros((6,len(GRID)+1),dtype=np.int64)
    mass = np.zeros_like(counts,dtype=float)
    nearest, low, high = np.full(6,np.inf), np.full(6,np.inf), np.zeros(6)
    centre_sum = np.zeros(3)
    received = 0
    with open("ranges.tsv","x") as ledger:
        center = read_host(RUN,ledger,pins)
        np.testing.assert_array_equal(center,expected["center"])
        assert (center>=0).all() and (center<box).all()
        for url, meta in zip(PARTS, expected["parts"], strict=True):
            assert meta["url"] == url
            print(url, flush=True)
            with Snapshot(url,ledger,3*1024**3) as s, h5py.File(s,"r") as f:
                assert pins[url] == (s.etag, s.size)
                np.testing.assert_array_equal(f["Header"].attrs["NumPart_ThisFile"],meta["counts"])
                for j in LABELS:
                    n = meta["counts"][j]
                    if not n:
                        continue
                    g = f[f"PartType{j}"]
                    for begin in range(0,n,524288):
                        sl = slice(begin,begin+524288)
                        x = g["Coordinates"][sl].astype(float)/h-center
                        x = (x - box*np.rint(x/box))*a
                        r = np.linalg.norm(x,axis=1)
                        m = g["Masses"][sl].astype(float)*(1.e10/h)
                        assert np.isfinite(r).all() and np.isfinite(m).all() and m.min()>0
                        nearest[j] = min(nearest[j],r.min())
                        low[j] = min(low[j],m.min())
                        high[j] = max(high[j],m.max())
                        idx = np.searchsorted(GRID,r,side="left")
                        counts[j] += np.bincount(idx,minlength=len(GRID)+1)
                        mass[j] += np.bincount(idx,weights=m,minlength=len(GRID)+1)
                        if j == 4:
                            inner = r<=2.
                            centre_sum += (x[inner]*m[inner,None]).sum(axis=0)
                    print(j,n,flush=True)
                received += sum(map(len,s.cache.values()))
    np.testing.assert_array_equal(counts.sum(axis=1),total)
    nc, mc = counts[:,:-1].cumsum(axis=1), mass[:,:-1].cumsum(axis=1)
    star = .9*mc[4,np.searchsorted(GRID,20.)]
    m200 = mc[:,-1].sum()
    offset = np.linalg.norm(centre_sum)/mc[4,np.searchsorted(GRID,2.)]
    host = dict(run=RUN, h=h, scale_factor=a, box_ckpc=box, bytes_read=received,
                center_ckpc=center.tolist(), softening_dm_pc=20., r200m_approx_kpc=174.,
                Mstar90=star, approx_M200m=m200, reference_M200m=1.63e11, reference_Mstar90=3.7e8,
                particles={}, selection=match(star))
    data = dict(radius=GRID)
    for j, label in LABELS.items():
        host["particles"][label] = dict(snapshot_n=int(total[j]), n_inside=int(nc[j,-1]),
            closest_kpc=nearest[j], mass_inside=mc[j,-1], particle_mass_range=[low[j],high[j]])
        data[label+"_count"], data[label+"_mass"] = nc[j],mc[j]
    host["particles"]["star"]["centroid_offset_2kpc"] = offset
    print(host,flush=True)
    np.testing.assert_allclose([low[1],high[1]],4400.,rtol=.06)
    assert abs(m200/1.63e11-1)<.1 and abs(star/3.7e8-1)<.1 and offset<.5 and nc[1,-1]>=1000000
    keep = (GRID<=50.) & (GRID<nearest[2])
    assert keep.any() and not nc[2,keep].any()
    host.update(clean_to_50_kpc=bool(nearest[2]>50.),last_clean_kpc=GRID[keep][-1])
    Path("host.json").write_text(json.dumps(host,indent=2,allow_nan=False)+"\n")
    np.savez_compressed("enclosed.npz",**{k:v[keep] for k,v in data.items()})
    Path("coverage.txt").write_text(("FULL_50" if nearest[2]>50 else "PARTIAL_ONLY")+"\n")


if __name__ == "__main__":
    main()
