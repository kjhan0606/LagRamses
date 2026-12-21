"""Identify two stellar populations without changing the FIRE-2 cutout."""
import sys
import json
from pathlib import Path
import h5py
import numpy as np

sys.path.insert(0, ".")
from remote import BASE, Remote


class Snapshot(Remote):
    block = 8*1024**2


host = Path("host.txt").read_text().strip()
with np.load(host+".npz", allow_pickle=False) as f:
    stars = f["star"]
m = stars[:,3]
assert m.min()>0
start = 0
chunks = []
with open("ranges.tsv","x") as ledger:
    if host=="m11c":
        meta = json.loads(Path("pin.json").read_text())
        assert meta["run"]=="m11c_res2100"
        pos = np.array(meta["center"])
        parts = meta["parts"]
    else:
        assert host in ("m11b","m11h")
        run = host+("_res2100" if host=="m11b" else "_res7100")
        pins = {}
        for line in Path("pin.tsv").read_text().splitlines():
            u,e,n,*_ = line.split("\t")
            assert pins.setdefault(u,(e,int(n)))==(e,int(n))
        url = BASE+run+"/track/host_coordinates.hdf5"
        with Remote(url,ledger,16*1024**2) as src,h5py.File(src,"r") as f:
            assert (src.etag,src.size)==pins[url]
            pos = f["host.position"][600,0].astype(float)
        url = BASE+run+"/output/snapshot_600.hdf5"
        parts = [dict(url=url,etag=pins[url][0],size=pins[url][1])]
    for part in parts:
        with Snapshot(part["url"],ledger,2*1024**3) as src,h5py.File(src,"r") as f:
            assert (src.etag,src.size)==(part["etag"],part["size"])
            hdr = f["Header"].attrs
            a,h = float(hdr["Time"]),float(hdr["HubbleParam"])
            assert abs(a-1.)<1.e-7
            box = hdr["BoxSize"]/h
            g = f["PartType4"]
            x = g["Coordinates"][:].astype(float)/h-pos
            x = a*(x-box*np.rint(x/box))
            take = np.linalg.norm(x,axis=1)<=20.
            mass = g["Masses"][:][take].astype(float)*(1.e10/h)
            end = start+len(mass)
            np.testing.assert_array_equal(stars[start:end,:4],np.column_stack([x[take],mass]))
            chunks.append(np.column_stack([g["Metallicity"][:,0][take],g["StellarFormationTime"][:][take]]))
            start = end
            print(host,start,flush=True)
assert start==len(stars)
labels = np.vstack(chunks)
assert np.isfinite(labels).all() and labels.min()>=0 and labels.max()<=1.000001
tags = {}
for key,y in zip(("metal","birth"),labels.T):
    order = np.argsort(y)
    cut = y[order[np.searchsorted(m[order].cumsum(),m.sum()/2)]]
    tags[key] = y<=cut
    print(key,"median",float(cut),"ties",int(sum(y==cut)))
    for group in (tags[key],~tags[key]):
        w = m[group]
        eff = w.sum()**2/(w@w)
        assert eff>=100
        print("count",len(w),"effective",float(eff),"fraction",float(w.sum()/m.sum()))
np.savez_compressed("tags.npz",**tags)
print("STELLAR_TAGS_VERIFIED")
