"""Dark matter accelerations at the native radii of two dwarf irregulars."""
import csv
import json

import numpy as np
from concurrent.futures import ThreadPoolExecutor
from scipy.special import ellipkm1, ellipe

G = 4.30091727003628e-6
ACC = 1.e6/3.0856775814913673e19
angles = {47: np.arange(120,211,15), 133: np.arange(66,166,11), 154: np.arange(60,391,30)}
distance = {47: 5.2, 133: 3.5, 154: 4.04}


def plane(dm, axis, radii, smooth):
    # Use the complementary parameter for accurate K near the ring.
    out = np.zeros((len(radii),len(smooth)))
    for j in range(0,len(dm),100000):
        block = dm[j:j+100000]
        x, mass = block[:,:3], block[:,3]
        z = x@axis
        s = np.linalg.norm(x-z[:,None]*axis,axis=1)
        for k,e in enumerate(smooth):
            z2 = z*z+e*e
            for i,r in enumerate(radii):
                p = (r+s)**2+z2
                m = (r-s)**2+z2
                val = ellipkm1(m/p)+(r*r-s*s-z2)/m*ellipe(1-m/p)
                out[i,k] += (val/np.sqrt(p))@mass/(np.pi*r)
    return G*ACC*out


ref = np.genfromtxt("forces.csv",names=True,delimiter=",",encoding="utf8",dtype=None)
rows, digest = [], {}
for host,count in (("m11b",1526278),("m11q",6871398)):
    with np.load(host+".npz",allow_pickle=False) as data:
        dm,gas = data["dm"],data["gas"]
    assert len(dm)==count
    use = gas[np.linalg.norm(gas[:,:3],axis=1)<10]
    axis = (use[:,3]*use[:,7])@np.cross(use[:,:3],use[:,4:7])
    axis /= np.linalg.norm(axis)
    for gal in ([47,133] if host=="m11b" else [47]):
        a = np.union1d(np.arange(2, 304 if gal==47 else 252, 2),angles[gal])
        r = a*distance[gal]*1000*np.pi/648000
        def parts(interval):
            return plane(dm,axis,interval,[.104])[:,0]
        with ThreadPoolExecutor(4) as pool:
            h = np.concatenate(list(pool.map(parts,np.array_split(r,8))))
        t = ref[(ref["host"]==host)&(ref["galaxy"]==gal)]
        ix = np.searchsorted(a,t["angle"])
        np.testing.assert_array_equal(a[ix],t["angle"])
        np.testing.assert_allclose(h[ix],t["plane104"],rtol=1.e-10,atol=0)
        assert np.all(h>0)
        digest[f"{gal}_{host}"] = dict(samples=len(r),max_abs=float(max(abs(h[ix]-t["plane104"]))))
        rows.extend(dict(host=host,gal=gal,angle=u,r=x,dark=v) for u,x,v in zip(a,r,h))
with open("dense.csv","x") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(json.dumps(digest,indent=2,allow_nan=False))
