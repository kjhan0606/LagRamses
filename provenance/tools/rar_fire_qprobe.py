"""Check the four public FIRE-2 m11q chunks and the stellar mass overlap."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, ".")
from remote import BASE, Remote

RUN = "m11q_res880"
URL = BASE+RUN+"/"
PARTS = [URL+f"output/snapdir_600/snapshot_600.{k}.hdf5" for k in range(4)]


def match(mass):
    name = "WALLABY J124433-021916"
    index = json.loads(Path("contract.json").read_text())["candidate_order"].index(name)
    draws = np.load("draws.npz", allow_pickle=False)
    result = {}
    with open("stellar.csv") as f:
        for r in csv.DictReader(f):
            if r["name"] != name or r["template_lines"] != "1":
                continue
            prior = r["prior"]
            d = draws[f"candidate{index}_{prior}_distance_mpc"]
            m = d**2 * float(r["enclosed_stellar_mass_per_DA_Mpc2"])
            assert len(d) == 4096 and np.isfinite(m).all() and m.min() > 0
            select = np.abs(np.log10(mass/m)) <= .3
            result[prior] = dict(median_mass=float(np.median(m)), n=int(select.sum()),
                                 offset=float(np.log10(mass/np.median(m))))
    assert len(result) == 2
    return result


def main():
    result = dict(approx=match(3.7e8), parts=[])
    print(result, flush=True)
    with open("ranges.tsv", "x") as ledger:
        with Remote(URL+"track/host_coordinates.hdf5", ledger, 32*1024**2) as s, h5py.File(s,"r") as f:
            assert np.asarray(f["snapshot.index"]).reshape(-1)[-1] == 600
            result["center"] = f["host.position"][600,0].tolist()
        for url in PARTS:
            print(url, flush=True)
            with Remote(url, ledger, 32*1024**2) as s, h5py.File(s,"r") as f:
                h = f["Header"].attrs
                print(list(f), h["NumPart_ThisFile"], h["NumPart_Total"], flush=True)
                common = {k: np.asarray(h[k]).tolist() for k in
                          ("NumPart_Total","BoxSize","Time","Redshift","HubbleParam","NumFilesPerSnapshot","MassTable")}
                assert result.setdefault("common", common) == common
                assert h["NumFilesPerSnapshot"] == 4 and abs(h["Redshift"]) < 1.e-7
                assert abs(h["Time"] - 1.) < 1.e-7 and .65 < h["HubbleParam"] < .73
                n = np.array(h["NumPart_ThisFile"], dtype=np.int64)
                assert not n[3] and not n[5]
                total = 0
                for j in np.flatnonzero(n):
                    g = f[f"PartType{j}"]
                    for ds, shape in (("Coordinates", (n[j],3)), ("Masses", (n[j],))):
                        d = g[ds]
                        assert d.shape == shape
                        total += d.nbytes
                        print(j, ds, d.dtype, d.chunks, d.id.get_storage_size(), flush=True)
                result["parts"].append(dict(url=url, counts=n.tolist(), size=s.size, etag=s.etag, bytes_needed=total))
    np.testing.assert_array_equal(np.sum([p["counts"] for p in result["parts"]],axis=0), common["NumPart_Total"])
    Path("metadata.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
