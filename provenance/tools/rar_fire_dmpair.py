"""Paired dark-particle sampling errors conditional on two measured m11b density fields."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.ndimage import map_coordinates
sys.path.insert(0, ".")
import response as op
from native import G, SI, frame, unit, poisson, write
from remote import Remote, BASE


def load(name):
    with open(name+".csv") as stream:
        return list(csv.DictReader(stream))


pins = {}
for name in ("old.tsv","checked.tsv"):
    with open(name) as stream:
        for key, etag, size, *other in csv.reader(stream,delimiter="\t",quoting=csv.QUOTE_NONE):
            pins[key] = (etag,int(size))
host = json.loads(Path("host.json").read_text())
summary = json.loads(Path("summary.json").read_text())
assert host["run"] == summary["run"] == "m11b_res2100"
root = BASE+host["run"]+"/"
track = root+"track/host_coordinates.hdf5"
times = np.loadtxt("times.txt")
dt = (times[598,3]-times[600,3])*(31557600.e9/3.0856775814913673e16)
cent = np.array(host["center_ckpc"])
with np.load("cells.npz", allow_pickle=False) as z:
    normal = frame(z["gas"],10.)
    ref = z["dm"][:,:4]
e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal,e1)
t = np.arange(256)*2*np.pi/256
op.rays = np.cos(t[:,None])*e1 + np.sin(t[:,None])*e2


class Source(Remote):
    block = 16*1024**2


groups = {}
with open("ranges.tsv","x") as ledger:
    with Remote(track,ledger,16*1024**2) as src, h5py.File(src,"r") as f:
        assert pins[track] == (src.etag,src.size)
        np.testing.assert_array_equal(f["host.position"][600,0],cent)
        tracked = f["host.position"][598,0].astype(float)
    for j in (600,598):
        url = root+f"output/snapshot_{j}.hdf5"
        with Source(url,ledger,4*1024**3) as src, h5py.File(src,"r") as f:
            assert pins[url] == (src.etag,src.size)
            hd = f["Header"].attrs
            h,a = float(hd["HubbleParam"]),float(hd["Time"])
            assert h==host["h"] and abs(a-times[j,1])<1.e-7
            assert int(hd["NumFilesPerSnapshot"])==1
            box = hd["BoxSize"]/h
            origins = {"late":cent} if j==600 else {
                "track":tracked,"bulk":cent+np.array(summary["bulk_kms"])*dt*.5*(1.+1./a)}
            g = f["PartType1"]
            count = len(g["Coordinates"])
            assert count==hd["NumPart_Total"][1]==hd["NumPart_ThisFile"][1]
            sets = {k:[] for k in origins}
            for i in range(0,count,524288):
                sl = slice(i,i+524288)
                xyz = g["Coordinates"][sl].astype(float)/h
                for label,centre in origins.items():
                    z = xyz-centre
                    x = (z-box*np.rint(z/box))*a
                    use = np.linalg.norm(x,axis=1)<=20.
                    if use.any():
                        m = g["Masses"][sl][use].astype(float)*(1.e10/h)
                        ids = g["ParticleIDs"][sl][use]
                        assert ids.dtype.kind in "iu"
                        sets[label].append((ids.astype(np.uint64),np.column_stack([x[use],m])))
            for label,records in sets.items():
                ids = np.concatenate([z[0] for z in records])
                p = np.vstack([z[1] for z in records])
                assert len(ids)==len(np.unique(ids))==len(p)>1_000_000
                if label=="late":
                    np.testing.assert_array_equal(p,ref)
                groups[label] = (ids,p)
            print(j,count,sum(map(len,src.cache.values())),flush=True)
        del src

archive = load("fields")
evolution = load("evolution")
rows = []
for n,L in ((256,64.),(384,96.),(512,64.)):
    op.n,op.dx = n,L/n
    # The two rows below transpose the force measurement down to individual masses.
    weights = {key:[] for key in groups}
    for radius in (8.25,10.25):
        kernel = poisson(op.transpose_ring(radius),op.dx,.25)
        for label,(_,p) in groups.items():
            y = map_coordinates(kernel,(n-1)/2+p[:,:3].T/op.dx,order=1,mode="grid-wrap")
            weights[label].append(y*p[:,3]*(4*np.pi*G/op.dx**3)*SI)
        del kernel
    for label in ("track","bulk"):
        sample = [r for r in archive if int(r["n"])==n and r["centre"]==label and float(r["r"]) in (8.25,10.25)]
        assert len(sample)==2
        b0,b1,d0,d1 = [np.array([float(r[k]) for r in sample]) for k in ("b0","b1","d0","d1")]
        source, = [r for r in evolution if int(r["n"])==n and r["centre"]==label]
        w0, w1 = np.array(weights[label]), np.array(weights["late"])
        for w,d in [(w0,d0),(w1,d1)]:
            np.testing.assert_allclose(w.sum(axis=1),d,rtol=1.e-9,atol=0)
        a,b = groups[label][0],groups["late"][0]
        same,i0,i1 = np.intersect1d(a,b,assume_unique=True,return_indices=True)
        np.testing.assert_array_equal(groups[label][1][i0,3],groups["late"][1][i1,3])
        ok0,ok1 = np.ones(len(a),bool),np.ones(len(b),bool)
        ok0[i0],ok1[i1] = False,False

        def effects(w,total):
            # Linear response and exact change on deleting a particle with no global rescaling.
            q = w/total[:,None]
            assert q.max()<1.
            return np.stack([(q[1]-q[0])/np.log(10.),np.log1p(-q[1])/np.log(10.)-np.log1p(-q[0])/np.log(10.)])

        for key in ("actual","dm_term","frozen"):
            early = effects(w0,b0+d0)
            late = effects(w1,b1+d1)
            if key=="dm_term":
                early = (early+effects(w0,b1+d0))/2
                late = (late+effects(w1,b0+d1))/2
            if key=="frozen":
                early = early-effects(w0,b1+d0)
                late = np.zeros_like(late)
            paired = late[:,i1]-early[:,i0]
            switch = np.hstack([late[:,ok1],-early[:,ok0]])
            all_effects = np.hstack([paired,switch])
            err = np.linalg.norm(all_effects,axis=1)
            independent = np.sqrt((early[0]@early[0])+(late[0]@late[0]))
            assert abs(err[1]/err[0]-1)<.01
            observed = float(source[key])
            rows.append(dict(n=n,centre=label,quantity=key,change=observed,
                             paired_rms=err[0],delete_rms=err[1],unpaired_rms=independent,
                             shared=len(same),leaving=int(ok0.sum()),entering=int(ok1.sum()),
                             edge_var_fraction=(switch[0]@switch[0])/err[0]**2,
                             units_of_rms=observed/err[0]))
        print(n,label,len(same),flush=True)
assert len(rows)==18
write("sampling",rows)
print("M11B_ID_VERIFIED")
