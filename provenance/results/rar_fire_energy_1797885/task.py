"""Match the public FIRE-2 specific internal energy to every m11h aperture cell."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, ".")
from remote import BASE, Remote


class Source(Remote):
    block = 8388608


host = json.loads(Path("m11h_host.json").read_text())
assert host["run"]=="m11h_res7100"
with np.load("m11h_native.npz",allow_pickle=False) as f:
    gas = f["gas"]
with open("probe.tsv") as f:
    pins = {a:(b,int(c)) for a,b,c,*_ in csv.reader(f,delimiter="\t",quoting=csv.QUOTE_NONE)}
url = BASE+host["run"]+"/output/snapshot_600.hdf5"
with open("ranges.tsv","x") as log, Source(url,log,1024**3) as s, h5py.File(s,"r") as f:
    assert pins[url]==(s.etag,s.size)
    hdr = f["Header"].attrs
    h,a = float(hdr["HubbleParam"]),float(hdr["Time"])
    box = hdr["BoxSize"]/h
    assert abs(a-1)<1.e-7 and h==host["h"]
    g = f["PartType0"]
    n = len(g["Coordinates"])
    assert n==host["particles"]["gas"]["snapshot_n"]
    offset = 0
    energy = np.empty(len(gas))
    for j in range(0,n,524288):
        sl = slice(j,j+524288)
        x = g["Coordinates"][sl].astype(float)/h-host["center_ckpc"]
        x = (x-box*np.rint(x/box))*a
        use = np.linalg.norm(x,axis=1)<=20.
        if not use.any():
            continue
        k = slice(offset,offset+use.sum())
        np.testing.assert_array_equal(x[use],gas[k,:3])
        np.testing.assert_array_equal(g["Masses"][sl][use].astype(float)*(1.e10/h),gas[k,3])
        energy[k] = g["InternalEnergy"][sl][use]
        offset += use.sum()
    assert offset==len(gas) and np.isfinite(energy).all() and np.all(energy>0.)
    print("cells",offset,"specific thermal energy (km/s)^2",energy.min(),energy.max())
np.save("energy.npy",energy,allow_pickle=False)
print("FIRE_ENERGY_VERIFIED")
