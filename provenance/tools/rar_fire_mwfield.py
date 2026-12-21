"""Accumulate the inner 30 kpc of a pinned FIRE-2 host in RAM, then solve the forces."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
sys.path.insert(0,".")
from native import SI, assign, check, field_at, frame, phantom, poisson, unit, write
from remote import BASE, Remote


class Snapshot(Remote):
    block = 16*1024**2


host = Path("host.txt").read_text().strip()
meta = json.loads(Path("pin.json").read_text())
assert meta["run"]==host+"_res7100"
radius,mtot,mstar = {"m12i":(336.,1.18e12,6.3e10),"m12f":(380.,1.71e12,7.9e10),
                     "m12m":(371.,1.58e12,1.1e11)}[host]
head = meta["header"]
h,a = head["HubbleParam"],head["Time"]
center,velocity = np.array(meta["center"]),np.array(meta["velocity"])
box = head["BoxSize"]/h
assert (center>=0).all() and (center<box).all() and abs(a-1)<1.e-6
counts = np.zeros(6,dtype=int)
limits = (20.,30.,radius)
inside = np.zeros((6,len(limits)),dtype=int)
mass = np.zeros_like(inside,dtype=float)
coarse = box
cloud = {0:[],1:[],4:[]}
received = 0
check()
with open("ranges.tsv","x") as ledger:
    for i,part in enumerate(meta["parts"]):
        url = BASE+meta["run"]+f"/output/snapdir_600/snapshot_600.{i}.hdf5"
        assert part["url"]==url
        with Snapshot(url,ledger,5*1024**3) as src,h5py.File(src,"r") as f:
            assert (src.size,src.etag)==(part["size"],part["etag"])
            for k,val in head.items():
                np.testing.assert_array_equal(f["Header"].attrs[k],val)
            np.testing.assert_array_equal(f["Header"].attrs["NumPart_ThisFile"],part["counts"])
            for j in (2,4,0,1):
                n = part["counts"][j]
                if not n:
                    continue
                g = f[f"PartType{j}"]
                for start in range(0,n,524288):
                    sl = slice(start,start+524288)
                    x = g["Coordinates"][sl].astype(float)/h-center
                    x = a*(x-box*np.rint(x/box))
                    dist = np.linalg.norm(x,axis=1)
                    m = g["Masses"][sl].astype(float)*(1.e10/h)
                    assert np.isfinite(dist).all() and np.isfinite(m).all() and m.min()>0
                    counts[j] += len(m)
                    for ii,r in enumerate(limits):
                        keep = dist<=r
                        inside[j,ii] += keep.sum()
                        mass[j,ii] += m[keep].sum()
                    if j==2:
                        coarse = min(coarse,float(dist.min()))
                        assert coarse>20.
                        continue
                    take = dist<=30.
                    if take.any():
                        block = [x[take],m[take]]
                        if j==0:
                            v = g["Velocities"][sl][take].astype(float)*np.sqrt(a)-velocity
                            neutral = g["NeutralHydrogenAbundance"][sl][take].astype(float)
                            assert neutral.min()>=0 and neutral.max()<=1.00001
                            block.extend([v,neutral])
                        cloud[j].append(np.column_stack(block))
                print(host,i,j,counts[j],inside[j].tolist(),flush=True)
            received += sum(len(z) for z in src.cache.values())
            assert received<24*1024**3
np.testing.assert_array_equal(counts,head["NumPart_Total"])
for j in cloud:
    cloud[j] = np.vstack(cloud[j])
    assert np.isfinite(cloud[j]).all() and len(cloud[j])==inside[j,1]
    np.testing.assert_allclose(cloud[j][:,3].sum(),mass[j,1],rtol=1.e-10)
vsum = float(mass[:,2].sum())
ms = .9*mass[4,0]
stars = cloud[4]
sel = np.linalg.norm(stars[:,:3],axis=1)<2
offset = np.linalg.norm(np.average(stars[sel,:3],axis=0,weights=stars[sel,3]))
axis = frame(cloud[0],10.)
audit = dict(host=host,limits_kpc=limits,counts=counts.tolist(),inside=inside.tolist(),mass=mass.tolist(),
             M200m=vsum,Mstar90=ms,expected_M200m=mtot,expected_Mstar90=mstar,nearest_coarse=coarse,
             offset_kpc=offset,gas_axis=axis.tolist(),received_bytes=received)
Path("audit.json").write_text(json.dumps(audit,allow_nan=False,indent=2)+"\n")
print(host,"mass check",vsum/mtot,ms/mstar,offset,coarse,flush=True)
assert abs(vsum/mtot-1)<.1 and abs(ms/mstar-1)<.1 and offset<.5 and inside[1,2]>=1000000

e1 = unit(np.cross(axis,np.eye(3)[np.argmin(abs(axis))]))
angle = np.arange(256)*2*np.pi/256
rays = np.cos(angle[:,None])*e1+np.sin(angle[:,None])*np.cross(axis,e1)
radii = np.arange(.75,18.,.5)
points = (radii[:,None,None]*rays).reshape(-1,3)
gas = cloud[0]
z = gas[:,:3]@axis
radial = gas[:,:3]-z[:,None]*axis
R = np.linalg.norm(radial,axis=1)
w = gas[:,3]*gas[:,7]
vphi = np.einsum("ij,ij->i",np.cross(axis,radial),gas[:,4:7])/np.maximum(R,1.e-12)
stream = []
for r in radii:
    sel = (R>=r-.25)&(R<r+.25)&(abs(z)<1)&(w>0)
    wt = w[sel]
    eff = wt.sum()**2/(wt@wt) if len(wt) else 0.
    v = np.average(vphi[sel],weights=wt) if len(wt) else 0.
    stream.append(dict(neff=eff,vphi=v,rot=SI*v*abs(v)/r,count=int(sel.sum())))
rows = []
for cut in (20,30):
    if cut>=coarse:
        print("contaminated",cut,flush=True)
        continue
    part = {}
    for j,p in cloud.items():
        part[j] = p if cut==30 else p[np.linalg.norm(p[:,:3],axis=1)<=cut]
        np.testing.assert_allclose(part[j][:,3].sum(),mass[j,limits.index(cut)],rtol=1.e-10)
    for n,L in ([(256,64.),(384,96.),(512,64.)] if cut==20 else [(384,96.)]):
        dx = L/n
        def evaluate(phi):
            vec = field_at(phi,dx,points).reshape(len(radii),len(rays),3)
            grav = -SI*np.einsum("ijk,jk->ij",vec,rays)
            assert np.isfinite(grav).all()
            return grav
        def density(components):
            return assign([part[j][k:k+524288] for j in components
                           for k in range(0,len(part[j]),524288)],n,dx)
        phi = poisson(density([0,4]),dx,.25)
        baryon = evaluate(phi)
        extra = poisson(phantom(phi,dx),dx)
        qumond = evaluate(phi+extra)
        np.testing.assert_allclose(qumond,baryon+evaluate(extra),rtol=1.e-8,atol=1.e-20)
        del extra
        dark = poisson(density([1]),dx,.25)
        total = evaluate(phi+dark)
        np.testing.assert_allclose(total,baryon+evaluate(dark),rtol=1.e-8,atol=1.e-20)
        del dark,phi
        for i,r in enumerate(radii):
            row = dict(host=host,n=n,L=L,cut=cut,r=r,**stream[i])
            for key,v in (("bar",baryon[i]),("Q",qumond[i]),("native",total[i])):
                row[key] = v.mean()
                row[key+"_quad"] = abs(v[::2].mean()-v[1::2].mean())/2
                row[key+"_az"] = v.std()
            rows.append(row)
        print(host,"field verified",n,L,cut,flush=True)
    del part
write("rings",rows)
print("MW_FIELDS_VERIFIED")
