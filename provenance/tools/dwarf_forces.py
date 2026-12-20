"""Dark matter accelerations at the native radii of two dwarf irregulars."""
import csv
import json

import numpy as np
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


rows, summary = [], {}
for host, count, mstar in [("m11b",1526278,4.5e7),("m11q",6871398,3.7e8)]:
    galaxies = [47,133,154] if host=="m11b" else [47]
    with np.load(host+".npz",allow_pickle=False) as data:
        dm, gas = data["dm"],data["gas"]
        star20 = data["star"][:,3].sum()
    d = np.linalg.norm(dm[:,:3],axis=1)
    assert len(d)==count and d.max()<=20 and (dm[:,3]>0).all()
    g = gas[np.linalg.norm(gas[:,:3],axis=1)<10]
    axis = (g[:,3]*g[:,7])@np.cross(g[:,:3],g[:,4:7])
    axis /= np.linalg.norm(axis)
    summary[host] = dict(n_dm=count,stellar_mass20=star20,catalogue_mass=mstar,axis=axis.tolist())
    groups = [(gal,a,a*distance[gal]*1000*np.pi/648000) for gal in galaxies for a in angles[gal]]
    r = np.array([t[2] for t in groups])
    h = plane(dm,axis,r,[.052,.104,.208])
    assert np.all(h>0)
    if host=="m11b":
        with np.load("shell.npz",allow_pickle=False) as src:
            extra = src["dm"]
        assert count+len(extra)==4272461
        wide = h[:,1]+plane(extra,axis,r,[.104])[:,0]
    else:
        wide = [None]*len(r)
    for i,(gal,a,x) in enumerate(groups):
        inner = d<=x
        sph = G*ACC*dm[inner,3].sum()/x**2
        rows.append(dict(host=host,galaxy=gal,angle=a,kpc=x,n_dm=int(inner.sum()),stellar=mstar,
                         sphere=sph,plane52=h[i,0],plane104=h[i,1],plane208=h[i,2],wide104=wide[i]))

ref = np.genfromtxt("halo.csv",names=True,delimiter=",")
old = [t for t in rows if t["galaxy"]==154]
np.testing.assert_array_equal([t["n_dm"] for t in old],ref["count"])
for key,source in [("sphere","sphere"),("plane52","plane20_52"),("plane104","plane20_104"),
                   ("plane208","plane20_208"),("wide104","plane114_104")]:
    np.testing.assert_allclose([t[key] for t in old],ref[source]*1.e-12,rtol=1.e-9,atol=0)
with open("forces.csv","x") as f:
    w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
summary["replayed_rings"] = len(old)
summary["acceleration"] = "m/s^2"
print(json.dumps(summary,allow_nan=False,indent=2))
