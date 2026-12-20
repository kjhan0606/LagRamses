"""Time series in five more FIRE-2 Core hosts. Use no accelerations to infer gas transport."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0,".")
from remote import BASE, Remote
from native import frame,unit


class Source(Remote):
    block = 16*1024**2


def metadata(name):
    return json.loads(Path(name+".json").read_text())


pins = {
    "m11b":{598:["5feffe81-c202c9dd"],599:["5feffea0-c2043b9b"]},
    "m11d":{598:["58a6f57b-b09fc6a0"],599:["58a6f26c-b09fc524"]},
    "m11e":{598:["58a6466e-7ecd5174"],599:["58a646b9-7ecd49b8"]},
    "m11i":{598:["5900f7e3-38ea7be8"],599:["5900f7ee-38ea7ae4"]},
    "m11q":{598:["5b237f7d-c68c709a","5b237ffb-a912df4d","5b23807d-9d2a5be6","5b238100-a9fdccc3"],
            599:["5b23801f-b60ac3b2","5b238091-aa356cb6","5b238109-a9c107e3","5b23817a-ac3f5185"]},
}
host,summary = metadata("host"),metadata("summary")
run = host["run"]
name = run.split("_")[0]
assert run==summary["run"] and name==sys.argv[1] and host["last_clean_kpc"]>=20.
bulk = np.array(summary["bulk_kms"])
centre = np.array(host["center_ckpc"])
conversion = 31557600.e9/3.0856775814913673e16
times = np.loadtxt("times.txt")
assert times.shape[0]==601 and np.array_equal(times[:,0],np.arange(601))
epochs = {j:(times[j,1],times[j,3]) for j in (598,599,600)}
assert 0.002 < epochs[600][1]-epochs[599][1] < .0025
with np.load("cells.npz",allow_pickle=False) as data:
    gas = data["gas"]
normal = frame(gas,10.)
epochs_out = []
with open("old.tsv") as src:
    old = {a:(b,int(c)) for a,b,c,*_ in csv.reader(src,delimiter="\t",quoting=csv.QUOTE_NONE)}


def read_epoch(j,ledger):
    count = 4 if name=="m11q" else 1
    chunks = []
    dt = (epochs[j][1]-epochs[600][1])*conversion
    read_n = 0
    for i in range(count):
        leaf = f"snapdir_{j}/snapshot_{j}.{i}.hdf5" if count>1 else f"snapshot_{j}.hdf5"
        url = BASE+run+"/output/"+leaf
        with Source(url,ledger,4*1024**3) as src,h5py.File(src,"r") as f:
            if j==600:
                assert (src.etag,src.size)==old[url]
            else:
                tag = pins[name][j][i]
                assert (src.etag,src.size)==('"'+tag+'"',int(tag.split("-")[1],16))
            hdr = f["Header"].attrs
            h,a = float(hdr["HubbleParam"]),float(hdr["Time"])
            assert int(hdr["NumFilesPerSnapshot"])==count
            assert abs(a-epochs[j][0])<1.e-7 and h==host["h"],(a,h)
            box = hdr["BoxSize"]/h
            origin = centre+bulk*dt*.5*(1.+1./a)
            g = f["PartType0"]
            n = len(g["Coordinates"])
            assert n==hdr["NumPart_ThisFile"][0]
            read_n += n
            for k in range(0,n,524288):
                sl = slice(k,k+524288)
                x = g["Coordinates"][sl].astype(float)/h-origin
                x = (x-box*np.rint(x/box))*a
                use = np.linalg.norm(x,axis=1)<=20.
                if not use.any():
                    continue
                m = g["Masses"][sl][use].astype(float)*(1.e10/h)
                if j==600:
                    chunks.append(np.column_stack([x[use],m,g["InternalEnergy"][sl][use]]))
                else:
                    v = g["Velocities"][sl][use].astype(float)*np.sqrt(a)-bulk
                    neutral = g["NeutralHydrogenAbundance"][sl][use].astype(float)
                    chunks.append(np.column_stack([x[use],m,v,neutral]))
            print(j,i,n,sum(map(len,src.cache.values())),flush=True)
            total_n = int(hdr["NumPart_Total"][0])
    assert read_n==total_n
    out = np.vstack(chunks)
    assert np.isfinite(out).all() and out[:,3].min()>0
    if j==600:
        np.testing.assert_array_equal(out[:,:4],gas[:,:4])
        assert out[:,4].min()>0
        np.save("energy.npy",out[:,4],allow_pickle=False)
        return gas
    assert 0<=out[:,7].min()<=out[:,7].max()<=1.00001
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
                    epochs_out.append(dict(j=j,t=(epochs[j][1]-epochs[600][1])*conversion,
                                           tracer=tracer,width=b,height=H,r=r,mass=w.sum(),
                                           vr=w@vr/w.sum(),vp=w@vp/w.sum(),moment=w@(R*vr)))
    print(j,len(z),z[:,3].sum(),flush=True)


with open("ranges.tsv","x") as ledger:
    for j in (600,599,598):
        process(j,read_epoch(j,ledger))
with open("moments.csv","x",newline="") as f:
    writer = csv.DictWriter(f,list(epochs_out[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(epochs_out)
assert len(epochs_out)==324
print("FIRE_SERIES_VERIFIED")
