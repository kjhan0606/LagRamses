"""Extend the existing map-only DDO 47 solutions across the whole beam footprint."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from scipy.ndimage import map_coordinates

sys.path.insert(0,"provenance/tools")
from ddo168_field import SkyCoord, plane, match, volume, KPC_CM, UNITS_TIME_S, A0_CGS, discrete_reference


ref = np.genfromtxt("profiles.csv",delimiter=",",names=True,dtype=None,encoding="utf8")
ref = ref[(ref["gal"]==47)&(ref["host"]=="m11b")&(ref["kind"]=="plane104")]
a = np.arange(1,303)
r = a*5200*np.pi/648000
u = np.arange(512)*2*np.pi/512
cx,cy = np.cos(u),np.sin(u)
def sample(field,n):
    xy = [(n-1)/2+n*r[:,None]*w/32 for w in (cx,cy)]
    xyz = xy+[np.full_like(xy[0],(n-1)/2)]
    x,y = [map_coordinates(field[k],xyz,order=1) for k in (0,1)]
    return -(x*cx+y*cy).mean(axis=1)*32*KPC_CM/(100*UNITS_TIME_S**2)


masks, rows, errors = {}, [], []
for i in range(4):
    tag = ("NA","R")[i%2]
    inc = (37.4,30.)[i//2]
    w,flux = match(Path(f"DDO47_{tag}_X0_P_R.FITS"),18.)
    x0,y0 = w.world_to_pixel(SkyCoord("07h41m54.6s","+16d48m10s"))
    y,x = np.indices(flux.shape)
    e,n = w.pixel_scale_matrix@np.array([(x-x0).ravel(),(y-y0).ravel()])*3600
    use = np.hypot(e,n)<320
    gas,_ = plane((e[use],n[use],flux.ravel()[use]*235600*5.2**2*1.33),
                  inc,scale=5.2*1000*np.deg2rad(1/3600),pa=np.deg2rad(310.))
    masks[f"gas{i}"] = gas
    axis = (np.arange(512)-255.5)*.0625
    star = np.exp(-np.hypot(axis[:,None],axis)/1.37)
    star *= 10**(.4*(4.83+15.5))/star.sum()
    for ml,cells in ((.5,256),(1.,256),(2.,256),(1.,512)):
        print(i,ml,cells,flush=True)
        mesh = "fine" if cells==512 else "base"
        t = ref[(ref["task"]==i)&(ref["ml"]==ml)&(ref["mesh"]==mesh)]
        assert len(t)==7 and np.all(t["inc"]==inc)
        g,q = discrete_reference(volume(star*ml,gas,32,cells),1/cells,A0_CGS*UNITS_TIME_S**2/(32*KPC_CM))
        b,total = sample(g,cells),sample(q,cells)
        del g,q
        j = np.searchsorted(a,t["angle"])
        for got,target in ((b[j],t["bar"]),(total[j],t["Q"])):
            np.testing.assert_allclose(got,target,rtol=1.e-9,atol=0)
            errors.append(float(max(abs(got/target-1))))
        rows.extend(dict(task=i,mesh=mesh,ml=ml,angle=aa,bar=bb,Q=qq) for aa,bb,qq in zip(a,b,total))
assert len(rows)==16*len(a)
np.savez_compressed("maps.npz",**masks)
with open("curves.csv","x") as f:
    writer = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
Path("summary.json").write_text(json.dumps(dict(max_relative=max(errors),native_points=112,fields=len(rows)),
                                          indent=2,allow_nan=False)+"\n")
