"""Assemble comparison tables using existing, unperturbed lower mass fields."""
import csv
import sys
import numpy as np
sys.path.insert(0,".")
from native import SI, frame, write

names = ("m11b","m11c","m11d","m11e","m11h","m11i","m11q","m11v")
for j,h in enumerate(names):
    with open(f"archive{j}.csv") as stream:
        arch = [t for t in csv.DictReader(stream) if int(t["sign"])==0]
    assert len(arch)==480 and all(t["host"]==h for t in arch)
    with np.load(h+".npz",allow_pickle=False) as src:
        cloud = {0:src["gas"]}
    axis = frame(cloud[0],10.)
    radii = np.arange(.75,18.,.5)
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
    data = []
    for n in (256,384,512):
        subset = {float(t["r"]):t for t in arch if int(t["n"])==n}
        for r,s in zip(radii,stream):
            row = subset[r]
            data.append(dict(host=h,n=n,L=row["length"],cut=20,r=r,**s,
                             bar=row["bar"],native=row["total"],Q=row["Q"]))
    write(h,data)
    print(h,"archived forces verified",flush=True)
