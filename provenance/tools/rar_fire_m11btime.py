"""Reconstruct the baryonic and dark forces over the measured m11b time interval."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, ".")
from native import A0, SI, assign, check, field_at, frame, phantom, poisson, unit, write
from remote import BASE, Remote


class Source(Remote):
    block = 16*1024**2


def read(name, delimiter=","):
    with open(name) as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def ranges(*names):
    db = {}
    for name in names:
        with open(name) as stream:
            for url, tag, size, lo, hi, sha in csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
                db[url,int(lo),int(hi)] = tag,int(size),sha
    return db


host = json.loads(Path("host.json").read_text())
summary = json.loads(Path("summary.json").read_text())
assert host["run"]==summary["run"]=="m11b_res2100"
url = BASE+host["run"]+"/"
times = np.loadtxt("times.txt")
np.testing.assert_array_equal(times[:,0],np.arange(601))
dt = times[598,3]-times[600,3]
assert -.0045 < dt < -.0044
with np.load("cells.npz",allow_pickle=False) as data:
    normal = frame(data["gas"],10.)
    final = {k:data[k][:,:4] for k in ("gas","star","dm")}
cent = np.array(host["center_ckpc"])
bulk = np.array(summary["bulk_kms"])
info = {"interval_Myr":-dt*1000}
early = {"track":{}, "bulk":{}}
old = ranges("old.tsv","previous.tsv")
with open("ranges.tsv","x") as ledger:
    with Remote(url+"track/host_coordinates.hdf5",ledger,16*1024**2) as src, h5py.File(src,"r") as f:
        np.testing.assert_array_equal(f["host.position"][600,0],cent)
        np.testing.assert_array_equal(f["host.velocity"][600,0],bulk)
        tracked = f["host.position"][598,0].astype(float)
    with Source(url+"output/snapshot_598.hdf5",ledger,4*1024**3) as src, h5py.File(src,"r") as f:
        hdr = f["Header"].attrs
        h, a = map(float, (hdr["HubbleParam"], hdr["Time"]))
        assert h==host["h"] and abs(a-times[598,1])<1.e-7
        assert int(hdr["NumFilesPerSnapshot"])==1
        assert src.etag=='"5feffe81-c202c9dd"' and src.size==int('c202c9dd',16)
        box = hdr["BoxSize"]/h
        origins = dict(track=tracked, bulk=cent+bulk*(dt*(31557600.e9/3.0856775814913673e16))*.5*(1.+1./a))
        info["centre_difference_pc"] = float(np.linalg.norm(tracked-origins["bulk"])*a*1000)
        assert info["centre_difference_pc"] < 1000.
        for p,key in ((2,"coarse"),(4,"star"),(0,"gas"),(1,"dm")):
            obj = f[f"PartType{p}"]
            count = len(obj["Coordinates"])
            assert count==hdr["NumPart_Total"][p]==hdr["NumPart_ThisFile"][p]
            chunks = {label:[] for label in early}
            closest = {label:np.inf for label in early}
            for i in range(0,count,524288):
                sl = slice(i,i+524288)
                pos = obj["Coordinates"][sl].astype(float)/h
                for label, origin in origins.items():
                    offset = pos-origin
                    x = a*(offset-box*np.rint(offset/box))
                    radius = np.linalg.norm(x,axis=1)
                    closest[label] = min(closest[label],float(radius.min()))
                    take = radius<=20.
                    if take.any():
                        assert p!=2
                        mass = obj["Masses"][sl][take].astype(float)*(1.e10/h)
                        chunks[label].append(np.column_stack([x[take],mass]))
            for label in early:
                if p==2:
                    assert closest[label]>20.
                    info[label+"_nearest_coarse_kpc"] = closest[label]
                else:
                    z = np.vstack(chunks[label])
                    assert np.isfinite(z).all() and z[:,3].min()>0.
                    early[label][key] = z
                    info[label+"_"+key] = dict(count=len(z),mass=float(z[:,3].sum()))
            print(key, count, sum(map(len,src.cache.values())),flush=True)
        info["snapshot_bytes_read"] = sum(map(len,src.cache.values()))
new = ranges("ranges.tsv")
shared = set(old).intersection(new)
assert len(shared)>10 and all(new[k]==old[k] for k in shared)
assert all(any(k[0].endswith(s) for k in shared) for s in ("snapshot_598.hdf5","host_coordinates.hdf5"))
info["verified_blocks"] = len(shared)
gas = early["bulk"]["gas"]
assert len(gas)==379357
np.testing.assert_allclose(gas[:,3].sum(),801305890.6700826,rtol=1.e-10)
z = gas[:,:3]@normal
R = np.linalg.norm(gas[:,:3]-z[:,None]*normal,axis=1)
matches = []
for t in read("moments.csv"):
    if t["tracer"]!="all" or int(t["j"])!=598:
        continue
    r,b,H = [float(t[k]) for k in ("r","width","height")]
    w = gas[:,3]*(np.maximum(1-((R-r)/b)**2,0.)*np.maximum(1-(z/H)**2,0.))**3
    matches.append(abs(w.sum()/float(t["mass"])-1))
assert len(matches)==54 and max(matches)<1.e-9
info["max_window_error"] = max(matches)
Path("audit.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal,e1)
theta = np.arange(256)*2*np.pi/256
rays = np.cos(theta[:,None])*e1 + np.sin(theta[:,None])*e2
nodes = np.arange(1,161)/8
points = (nodes[:,None,None]*rays).reshape(-1,3)


def measure(particles, n, dx):
    def ring(phi):
        g = field_at(phi,dx,points).reshape(160,256,3)
        return -(g*rays).sum(axis=2).mean(axis=1)*SI
    bar = poisson(assign([particles["star"],particles["gas"]],n,dx),dx,.25)
    b = ring(bar)
    q = b+ring(poisson(phantom(bar,dx),dx))
    del bar
    dark = ring(poisson(assign([particles["dm"]],n,dx),dx,.25))
    return b,q,dark


def D(g):
    assert g[65]>0 and g[81]>0
    return np.log10(g[81]/g[65])


def local(b):
    g = b[[65,81]]
    return np.diff(np.log10(g*(.5+np.sqrt(.25+A0*SI/g)))).item()


check()
rows, profiles = [], []
for n,L in ((256,64.),(384,96.),(512,64.)):
    late = measure(final,n,L/n)
    archive = [t for t in read("core.csv") if t["halo"]=="m11b" and int(t["n"])==n]
    np.testing.assert_array_equal([float(t["radius"]) for t in archive],nodes)
    b1,q1,d1 = late
    for k,v in (("bar",b1),("Q",q1),("total",b1+d1)):
        np.testing.assert_allclose(v,[float(t[k]) for t in archive],rtol=1.e-9,atol=1.e-23)
    for label,case in early.items():
        b0,q0,d0 = measure(case,n,L/n)
        ee, el, le, ll = D(b0+d0), D(b0+d1), D(b1+d0), D(b1+d1)
        dm = .5*((el-ee)+(ll-le))
        baryons = .5*((le-ee)+(ll-el))
        np.testing.assert_allclose(dm+baryons, ll-ee, rtol=0., atol=1.e-14)
        rows.append(dict(n=n,box=L,centre=label,early=ee,early_bar_late_dm=el,late_bar_early_dm=le,
                         late=ll,actual=ll-ee,bar_term=baryons,dm_term=dm,frozen=le-ee,
                         bar_change=D(b1)-D(b0),dm_change=D(d1)-D(d0),Q0=D(q0),Q1=D(q1),
                         Q_change=D(q1)-D(q0),local_change=local(b1)-local(b0)))
        for j,r in enumerate(nodes):
            profiles.append(dict(n=n,centre=label,r=r,b0=b0[j],q0=q0[j],d0=d0[j],
                                 b1=b1[j],q1=q1[j],d1=d1[j]))
        print(n,label,flush=True)
assert len(rows)==6 and len(profiles)==960
write("evolution",rows)
write("fields",profiles)
print("M11B_TIME_VERIFIED")
