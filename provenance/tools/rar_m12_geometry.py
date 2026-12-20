"""Check the low-M/L acceleration rise against the stellar orientation and a larger box."""
from pathlib import Path
import sys
import numpy as np
from rar_outer_speed import geometries, deposit, gravity, angles, conversion, write
distance = (47.2,56.7)[int(sys.argv[1])]
ml = .3
rows = []
for galaxy,frame,D,sm,hm,r,phase,pairs,window,sx,hx,angular in geometries(intermediate=True):
    if galaxy!="NGC5105":
        continue
    order = np.argsort(np.ravel(pairs))
    arc = np.ravel(pairs)[order]
    np.testing.assert_array_equal(arc,np.arange(40,69,4))
    kernel = np.stack([w for pair in window for w,_ in pair])[order]
    response = kernel@np.array([np.interp(phase,np.r_[0.,angles],np.r_[0.,v]) for v in np.eye(len(angles))]).T
    if not rows:
        store = dict(angles=angles,arc=arc)
    store[frame] = response
    ids = np.searchsorted(angles,arc[[0,-1]])
    d = distance/D
    rad = r*d
    for gas in (.8,1.,1.2):
        masses = sm*d**2*ml/.5,hm*d**2*gas
        for n in (256,384,512):
            box = (192. if n==384 else 128.)*d
            if frame=="HI" and n!=384:
                prev = np.load("previous.npz",allow_pickle=False)
                import csv
                with open("previous.csv") as f:
                    entry, = (t for t in csv.DictReader(f) if (float(t["D"]),float(t["ml"]),float(t["gas"]),int(t["n"]))==
                              (distance,ml,gas,n))
                key = entry["case"]
                np.testing.assert_allclose(prev["response"],response,atol=1.e-12)
                np.testing.assert_allclose(prev["radius"+key],rad)
                bar,q = (prev[k+key]*conversion/rad for k in ("vb2","vq2"))
            else:
                planes = [deposit(xy*angular*d,m,n,box) for xy,m in zip((sx,hx),masses)]
                bar,q = gravity(n,box,planes,rad)
            assert np.all(bar>0) and np.all(q>0)
            local = bar*.5*(1.+np.sqrt(1.+4.*1.2e-10/bar))
            for label,field in (("Q",q),("local",local)):
                vb2,vq2 = [g*rad/conversion for g in (bar,field)]
                target = response@np.sqrt(vq2)
                store.update({f"{key}{len(rows)}":v for key,v in dict(radius=rad,vb2=vb2,vq2=vq2,target=target).items()})
                mass = ((vq2-vb2)*rad)[ids]
                rows.append(dict(case=len(rows),D=distance,n=n,box=box,frame=frame,model=label,ml=ml,gas=gas,
                                 inner=target[0],outer=target[-1],mass_ratio=mass[1]/mass[0]))
            print(frame,distance,n,gas,flush=True)
assert len(rows)==36
write("grid",rows)
np.savez_compressed("discs.npz",**store)
print("M12_GEOMETRY_VERIFIED")
