"""Measure the two FIRE-2 Core halos selected by NGC 5105 stellar mass."""
from pathlib import Path
import json
import sys
import h5py
import numpy as np

sys.path.insert(0,".")
from remote import BASE, Remote

cases = [("m12r_res7100",321.,1.10e12,1.7e10,39000.,.68),
         ("m12z_res4200",307.,9.25e11,2.e10,21000.,.697)]
run,rvir,mtot,mstar,mp,href = cases[int(sys.argv[1])]
url = BASE+run+"/"
print(run,flush=True)
grid = np.r_[np.arange(1,6001)*.01,rvir]
count = np.zeros((6,len(grid)+1),dtype=np.int64)
mass = np.zeros_like(count,dtype=float)
nearest = np.full(6,np.inf)
center_sum = np.zeros(3)
second = np.zeros((3,3))
cloud = []
info = {}
files = []
received = 0


class Block(Remote):
    block = 8*1024**2


with open("ranges.tsv","x") as ledger:
    with Remote(url+"track/host_coordinates.hdf5",ledger,32*1024**2) as s,h5py.File(s,"r") as f:
        assert np.asarray(f["snapshot.index"]).reshape(-1)[-1]==600
        center = f["host.position"][600,0].astype(float)
        assert center.shape==(3,) and np.isfinite(center).all()
    k = 0
    while k==0 or k<info["NumFilesPerSnapshot"]:
        path = url+f"output/snapdir_600/snapshot_600.{k}.hdf5"
        print(path,flush=True)
        with Block(path,ledger,4*1024**3) as s,h5py.File(s,"r") as f:
            attr = f["Header"].attrs
            for key in ("NumPart_Total","BoxSize","Time","Redshift","HubbleParam","NumFilesPerSnapshot"):
                val = np.asarray(attr[key]).tolist()
                assert info.setdefault(key,val)==val
            h = info["HubbleParam"]
            a = info["Time"]
            box = info["BoxSize"]/h
            assert 0<info["NumFilesPerSnapshot"]<=64 and abs(h-href)<.001 and abs(a-1.)<1.e-6
            assert abs(info["Redshift"])<1.e-6 and (center>=0).all() and (center<box).all()
            n = np.array(attr["NumPart_ThisFile"],dtype=np.int64)
            assert n.shape==(6,) and not n[3] and not n[5]
            for j in np.flatnonzero(n):
                g = f[f"PartType{j}"]
                assert g["Coordinates"].shape==(n[j],3) and g["Masses"].shape==(n[j],)
                for i in range(0,n[j],524288):
                    sl = slice(i,i+524288)
                    x = g["Coordinates"][sl].astype(float)/h-center
                    x = (x-box*np.rint(x/box))*a
                    r = np.linalg.norm(x,axis=1)
                    m = g["Masses"][sl].astype(float)*(1.e10/h)
                    assert np.isfinite(r).all() and np.isfinite(m).all() and m.min()>0
                    nearest[j] = min(nearest[j],float(r.min()))
                    idx = np.searchsorted(grid,r)
                    count[j] += np.bincount(idx,minlength=len(grid)+1)
                    mass[j] += np.bincount(idx,weights=m,minlength=len(grid)+1)
                    if j==1:
                        assert m.min()>.92*mp and m.max()<1.08*mp
                        take = r<=60.
                        if take.any():
                            cloud.append((x[take],m[take]))
                    if j==4:
                        inner = r<=2.
                        center_sum += (m[inner,None]*x[inner]).sum(axis=0)
                        thin = r<=10.
                        second += x[thin].T@(m[thin,None]*x[thin])
                print("species",j,n[j],flush=True)
            received += sum(map(len,s.cache.values()))
            assert received<=8*1024**3
            files.append(dict(file=path,size=s.size,etag=s.etag,counts=n.tolist()))
        k+=1
np.testing.assert_array_equal(count.sum(axis=1),info["NumPart_Total"])
nc,mc = count[:,:-1].cumsum(axis=1),mass[:,:-1].cumsum(axis=1)
star90 = .90*mc[4,np.searchsorted(grid,20.)]
m200 = mc[:,-1].sum()
offset = np.linalg.norm(center_sum)/mc[4,np.searchsorted(grid,2.)]
ev,vec = np.linalg.eigh(second)
axis = vec[:,0]
print(star90,m200,offset,nearest,nc[1,-1],ev,flush=True)
assert ev[0]>0 and abs(star90/mstar-1)<.1 and abs(m200/mtot-1)<.1 and offset<.5
assert nc[1,-1]>=1000000 and nearest[2]>30.
# Bin with a shared centre. Radial truncation is applied separately during the force calculation.
cyl = np.zeros((1200,1200))
for x,m in cloud:
    z = np.abs(x@axis)
    R = np.sqrt(np.maximum(0.,np.sum(x*x,axis=1)-z*z))
    np.add.at(cyl,((R*20).astype(int),(z*20).astype(int)),m)
np.testing.assert_allclose(cyl.sum(),mc[1,-2],rtol=1.e-9)
detail = dict(run=run,header=info,center=center.tolist(),r200m_kpc=rvir,M200m=m200,Mstar90=star90,
              expected_Mstar90=mstar,expected_M200m=mtot,stellar_offset_kpc=offset,
              min_coarse_kpc=nearest[2],n_dm=int(nc[1,-1]),dm_first_kpc=nearest[1],
              short_axis=axis.tolist(),stellar_axes=np.sqrt(ev/ev.max()).tolist(),
              received=received,files=files)
Path("host.json").write_text(json.dumps(detail,indent=2,allow_nan=False)+"\n")
np.savez_compressed("enclosed.npz",radius=grid,mass=mc,count=nc)
np.savez_compressed("cyl.npz",mass=cyl,step=.05)
print("FIRE_M12_VERIFIED")
