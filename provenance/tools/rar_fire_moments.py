"""Use the two preceding public snapshots to measure changes in radial momentum."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0,".")
from remote import BASE, Remote
from native import frame, unit


class Source(Remote):
    block = 8388608


# Scale factors and cosmic ages (Gyr) from the public snapshot_times.txt.
epochs = {598:(.999681473,13.731635434,'"59031b56-ae8c3df0"',2928426480),
          599:(.999840796,13.733926683,'"59031b0d-ae8c36ac"',2928424620),
          600:(1.,13.736216022,'"59031b79-ae8c2f04"',2928422660)}
# Seconds in a Julian Gyr / km in a kpc. Our time unit is kpc/(km/s).
conv = 31557600.e9/3.0856775814913673e16
host = json.loads(Path("m11h_host.json").read_text())
bulk = np.array(json.loads(Path("m11h_summary.json").read_text())["bulk_kms"])
centre = np.array(host["center_ckpc"])
assert host["run"]=="m11h_res7100"
with np.load("m11h_native.npz",allow_pickle=False) as data:
    gas = data["gas"]
normal = frame(gas,10.)
epochs_out = []


def recent(j,log):
    if j==600:
        return gas
    url = BASE+host["run"]+f"/output/snapshot_{j}.hdf5"
    aref,age,etag,size = epochs[j]
    with Source(url,log,1536*1024**2) as stream,h5py.File(stream,"r") as f:
        assert (stream.etag,stream.size)==(etag,size)
        hdr = f["Header"].attrs
        h,a = float(hdr["HubbleParam"]),float(hdr["Time"])
        assert h==host["h"] and abs(a-aref)<1.e-7,(a,aref)
        box = hdr["BoxSize"]/h
        dt = (age-epochs[600][1])*conv
        # Fixed spin and bulk peculiar velocity, no redetermination of centres.
        origin = centre+bulk*dt*.5*(1.+1./a)
        g = f["PartType0"]
        n = len(g["Coordinates"])
        assert n==hdr["NumPart_ThisFile"][0]
        chunks = []
        for k in range(0,n,524288):
            sl = slice(k,k+524288)
            x = g["Coordinates"][sl].astype(float)/h-origin
            x = (x-box*np.rint(x/box))*a
            use = np.linalg.norm(x,axis=1)<=20.
            if not use.any():
                continue
            m = g["Masses"][sl][use].astype(float)*(1.e10/h)
            v = g["Velocities"][sl][use].astype(float)*np.sqrt(a)-bulk
            neutral = g["NeutralHydrogenAbundance"][sl][use].astype(float)
            chunks.append(np.column_stack([x[use],m,v,neutral]))
        out = np.vstack(chunks)
        assert np.isfinite(out).all() and out[:,3].min()>0 and 0<=out[:,7].min()<=out[:,7].max()<=1.00001
        return out


def process(j,z):
    x = z[:,:3]
    height = x@normal
    p = x-height[:,None]*normal
    R = np.linalg.norm(p,axis=1)
    er = unit(p)
    v = z[:,4:7]
    vr = (v*er).sum(axis=1)
    vp = (v*np.cross(normal,er)).sum(axis=1)
    for tracer,m in (("all",z[:,3]),("neutral_proxy",z[:,3]*z[:,7])):
        for b in (1.,1.5,2.):
            for H in (3.,6.,10.):
                for r in np.arange(7.25,10.,.5):
                    w = m*(np.maximum(1.-((R-r)/b)**2,0.)*np.maximum(1.-(height/H)**2,0.))**3
                    epochs_out.append(dict(j=j,t=(epochs[j][1]-epochs[600][1])*conv,
                                           tracer=tracer,width=b,height=H,r=r,mass=w.sum(),
                                           vr=w@vr/w.sum(),vp=w@vp/w.sum(),moment=w@(R*vr)))
    print(j,len(z),z[:,3].sum(),flush=True)


with open("ranges.tsv","x") as ledger:
    for j in (600,599,598):
        process(j,recent(j,ledger))
with open("moments.csv","x",newline="") as f:
    writer = csv.DictWriter(f,list(epochs_out[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(epochs_out)
print("FIRE_MOMENTS_VERIFIED")
