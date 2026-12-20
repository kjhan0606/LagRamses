"""Test the entire NGC 5105 disc grid at fixed FIRE halo mass and physical scale."""
from itertools import product
from pathlib import Path
import numpy as np
from rar_outer_speed import (geometries, deposit, gravity, angles, conversion, dm_v2,
                             halo_parameters, read, write)
from matplotlib import pyplot as plt

samples = read(Path("sensitivity.csv"))
galaxy,frame,D,sm,hm,r,phase,pairs,window,sx,hx,angular = next(
    t for t in geometries(intermediate=True) if t[0]=="NGC5105" and t[1]=="HI")
order = np.argsort(np.ravel(pairs))
arc = np.ravel(pairs)[order]
np.testing.assert_array_equal(arc,np.arange(40,69,4))
kernel = np.stack([w for pair in window for w,_ in pair])[order]
response = kernel@np.array([np.interp(phase,np.r_[0.,angles],np.r_[0.,v]) for v in np.eye(len(angles))]).T


# Verify all earlier coarse results and the five fine reruns against the independent beam implementation.
store = {"response":response,"angles":angles,"arc":arc}
ids = np.searchsorted(angles,arc[[0,-1]])
rows = []
for distance,ml,gas in product((47.2,56.7),(.3,.5,.7),(.8,1.,1.2)):
    d = distance/D
    rad = r*d
    masses = sm*d**2*ml/.5,hm*d**2*gas
    for n in (256,512):
        box = 128.*d
        planes = [deposit(xy*angular*d,m,n,box) for xy,m in zip((sx,hx),masses)]
        bar,q = gravity(n,box,planes,rad)
        assert np.all(bar>0) and np.all(q>0)
        vb2,vq2 = [g*rad/conversion for g in (bar,q)]
        target = response@np.sqrt(vq2)
        ref = [t for t in samples if float(t["D"])==distance and int(t["n"])==n and t["variant"]=="shared"
               and float(t["ml"])==ml and float(t["gas"])==gas]
        if ref:
            row, = ref
            np.testing.assert_allclose(target[[0,-1]],[float(row[k]) for k in ("qi","qo")],atol=1.e-8,rtol=0)
        store.update({f"{key}{len(rows)}":v for key,v in dict(radius=rad,vb2=vb2,vq2=vq2,target=target).items()})
        mass = ((vq2-vb2)*rad)[ids]
        rows.append(dict(case=len(rows),D=distance,n=n,ml=ml,gas=gas,mstar=masses[0].sum(),matched=int(bool(ref)),
                         inner=target[0],outer=target[-1],mass_ratio=mass[1]/mass[0]))
        print(len(rows),distance,ml,gas,n,target[0],target[-1],mass[1]/mass[0],flush=True)
assert len(rows)==36 and sum(t["matched"] for t in rows)==23
write("grid",rows)
np.savez_compressed("discs.npz",**store)
print("M12_DISC_GRID_VERIFIED")
