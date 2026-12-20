"""Identify the tracked centre and pin public data parts before extracting apertures."""
import json
import sys
from pathlib import Path
import numpy as np
import h5py
sys.path.insert(0, ".")
from remote import BASE, Remote

runs = ("m11a_res2100", "m11c_res2100", "m11v_res7100", "m11b_res2100")
with open("ranges.tsv", "x") as ledger:
    for run in runs:
        root = BASE+"mhd/"+run+"/"
        host = run[:4]
        info = dict(run=run, parts=[])
        track = root+"track/host_coordinates.hdf5"
        with Remote(track, ledger, 32*1024**2) as s, h5py.File(s, "r") as f:
            print(run, list(f), f["host.position"].shape, np.array(f["snapshot.index"]).reshape(-1)[-3:], flush=True)
            assert np.array(f["snapshot.index"]).reshape(-1)[-1] == 600
            c, v = (f["host."+k][-1, 0].astype(float) for k in ("position", "velocity"))
            assert c.shape == v.shape == (3,) and np.isfinite([c, v]).all()
            info.update(center=c.tolist(), velocity=v.tolist(), track=dict(url=track, size=s.size, etag=s.etag))
        chunks = 4 if host in ("m11a", "m11c") else 1
        for i in range(chunks):
            url = root+"output/"+("snapshot_600.hdf5" if chunks == 1 else f"snapdir_600/snapshot_600.{i}.hdf5")
            with Remote(url, ledger, 32*1024**2) as s, h5py.File(s, "r") as f:
                hdr = f["Header"].attrs
                attrs = {k: np.array(hdr[k]).tolist() for k in
                         ("NumPart_Total", "BoxSize", "Time", "HubbleParam", "NumFilesPerSnapshot", "Redshift")}
                assert info.setdefault("header", attrs) == attrs
                assert abs(attrs["Time"]-1.) < 1.e-7 and abs(attrs["Redshift"]) < 1.e-7
                assert attrs["NumFilesPerSnapshot"] == chunks and .65 < attrs["HubbleParam"] < .73
                n = np.asarray(hdr["NumPart_ThisFile"], dtype=int)
                print(host, i, n, s.size, flush=True)
                assert not n[3] and not n[5]
                for p in np.flatnonzero(n):
                    g = f[f"PartType{p}"]
                    assert g["Coordinates"].shape == (n[p], 3)
                    if p != 2:
                        assert g["Masses"].shape == (n[p],)
                    if p in (0, 4):
                        assert g["Velocities"].shape == (n[p], 3)
                    if p == 0:
                        assert g["NeutralHydrogenAbundance"].shape == (n[p],)
                info["parts"].append(dict(url=url, counts=n.tolist(), size=s.size, etag=s.etag))
        np.testing.assert_array_equal(np.sum([p["counts"] for p in info["parts"]], axis=0), attrs["NumPart_Total"])
        Path(host+".json").write_text(json.dumps(info, allow_nan=False, indent=2)+"\n")
print("FIRE_MHD_PINS_VERIFIED")
