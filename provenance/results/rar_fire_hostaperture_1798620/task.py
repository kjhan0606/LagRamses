"""Check every matched m11b pair in larger source apertures and project all circular fields."""
import sys
import csv
from collections import defaultdict
import numpy as np
from scipy.ndimage import gaussian_filter
sys.path.insert(0,".")
from native import frame,unit,SI,write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def key(t):
    return int(t["n"]),int(t.get("box",t.get("length"))),int(t.get("cut",20))


groups = defaultdict(list)
for name in ("core","outer7","outer8","outer9"):
    for t in read(name):
        if t.get("halo","m11b")=="m11b":
            groups[name,key(t)].append(t)
nodes = np.arange(1,161)/8
models = {}
for (name,k),lines in groups.items():
    np.testing.assert_array_equal([float(t["radius"]) for t in lines],nodes)
    F = np.array([[float(t[j]) for t in lines] for j in ("bar","total","Q")])
    assert np.min(F)>0
    if k in models:
        np.testing.assert_allclose(models[k],F,rtol=1.e-9,atol=1.e-24)
    models[k] = F
primary = [(512,64,20),(256,64,20),(384,96,20)]
keys = primary+sorted(set(models)-set(primary))
assert len(keys)==14
fields = np.array([models[k] for k in keys])
curves = np.sqrt(fields[:,1:]*nodes/SI)
candidates = [t for t in read("intrinsic") if t["step"]=="0.125" and t["last"]=="14.75"]
assert {t["host"] for t in candidates}=={"m11b"}
a,b = np.array([[float(t[k]) for t in candidates] for k in ("a","b")])
assert a.shape==b.shape==(len(candidates),)
ia,ib = np.searchsorted(nodes,[a,b])
delta = np.log10(fields[:,:,ib]/fields[:,:,ia])
np.testing.assert_allclose(delta[0].T,[[float(t[k]) for k in ("bar","total","Q")] for t in candidates],atol=1.e-12)
chosen, = np.flatnonzero([int(t["chosen"]) for t in candidates])
reverse = (delta[:,1,:]<0)&(delta[:,2,:]>0)
match = abs(delta[:,0,:])<=.03
assert match[:3].all()
np.testing.assert_array_equal(reverse[:3].all(axis=0),[int(t["reversal"]) for t in candidates])
tab = []
for ix,(n,box,cut) in enumerate(keys):
    tab.append(dict(n=n,box=box,cut=cut,dx=box/n,matched=sum(match[ix]),opposite=sum(reverse[ix]),
                    both=sum(match[ix]&reverse[ix]),bar=delta[ix,0,chosen],
                    total=delta[ix,1,chosen],Q=delta[ix,2,chosen]))
write("apertures",tab)

old = {(int(t["angle"]),int(float(t["beam"])),float(t["radius"])):t for t in read("rings")
       if t["halo"]=="m11b" and float(t["pixel"])==.1 and float(t["beam"]) in (1.,2.)}
assert len(old)==320
with np.load("m11b.npz",allow_pickle=False) as data:
    gas = data["gas"]
normal = frame(gas,10.)
e = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
pos = gas[:,:3]
w = gas[:,3]*gas[:,7]
s,c = np.sin(np.pi/3),np.cos(np.pi/3)
npix = 440
axis = (np.arange(npix)-(npix-1)/2)*.1
r = np.hypot(axis[:,None],axis[None,:]/c)
use = (r>=.5)&(r<15.)
h = (s*axis[:,None]/r)[use]
bin_id = np.floor(r[use]*8).astype(int)
centres = np.arange(6,119)
def add(v):
    data = np.bincount(bin_id,weights=v,minlength=120)
    return sum(data[centres+j] for j in (-2,-1,0,1))


def sky(angle,beam):
    pa = np.radians(angle)
    X = np.cos(pa)*e+np.sin(pa)*np.cross(normal,e)
    Y = np.cross(normal,X)
    x = pos@X
    R = np.hypot(x,pos@Y)
    pixel = [np.floor(t/.1+220).astype(int) for t in (x,pos@(c*Y-s*normal))]
    indices = np.ravel_multi_index(tuple(pixel),(npix,npix))
    def image(v):
        raw = np.bincount(indices,weights=w*v,minlength=npix**2).reshape(npix,npix)
        return gaussian_filter(raw,beam/.2354820045,mode="constant",truncate=4.)[use]
    light = image(1.)
    den = add(light*h*h)
    share = add(light)/light.sum()
    side = add(light*(h>0))/add(light)
    good = (den>0)&(share>=.01)&(side>=.2)&(side<=.8)
    def fit(v):
        return add(image(v)*h)/den
    gas_v = fit(gas[:,4:7]@(s*Y+c*normal))
    projected = np.array([fit(s*x*np.interp(R,np.r_[0.,nodes],np.r_[0.,curve])/R)
                          for curve in curves.reshape(-1,len(nodes))]).reshape(len(keys),2,-1)
    for j in range(0,80,4):
        t = old[angle,beam,centres[j]/8.]
        np.testing.assert_allclose([gas_v[j],*projected[:3,:,j].ravel()],
              [float(t[k]) for k in ("fit","total","Q","mid_total","mid_Q","wide_total","wide_Q")],
              rtol=0.,atol=1.e-7)
    return good,gas_v,projected,share,side

i,j = np.searchsorted(centres/8.,[a,b])
all_pairs,selected = [],[]
for beam in (1,2):
    support,signals,positive = [],[],[]
    for angle in range(0,360,45):
        good,v,V,share,side = sky(angle,beam)
        assert all(int(old[angle,beam,r]["regular"]) for r in np.arange(.75,10.5,.5))
        ok = good[i]&good[j]
        speeds = np.vstack([v,V.reshape(-1,len(v))])
        pos_ok = (speeds[:,i]>0)&(speeds[:,j]>0)
        ratio = np.divide(speeds[:,j],speeds[:,i],out=np.ones_like(speeds[:,i]),where=pos_ok)
        d = np.where(pos_ok,2*np.log10(ratio)+np.log10(a/b),np.nan)
        support.append(ok)
        signals.append(d)
        positive.append(pos_ok)
        for k,(n,box,cut) in enumerate(keys):
            selected.append(dict(beam=beam,angle=angle,n=n,box=box,cut=cut,regular=1,
                                 share_in=share[i[chosen]],share_out=share[j[chosen]],
                                 side_in=side[i[chosen]],side_out=side[j[chosen]],
                                 support=int(ok[chosen]),gas=d[0,chosen],
                                 total=d[1+2*k,chosen],Q=d[2+2*k,chosen]))
    D = np.array(signals)
    valid = np.array(support)&np.array(positive)[:,:7].all(axis=1)
    for k,t in enumerate(candidates):
        r = D[:,1:,k].reshape(8,len(keys),2)
        y = D[:,0,k]
        both = (r[:,:,0]<0)&(r[:,:,1]>0)
        test = valid[:,k]
        primary_sign = both[:,:3].all(axis=1)
        all_sign = both.all(axis=1)
        all_pairs.append(dict(beam=beam,a=a[k],b=b[k],stable=t["stable"],chosen=t["chosen"],
                        primary=int(reverse[:3,k].all()),apertures=int((reverse[:,k]&match[:,k]).all()),
                        usable=sum(test),opposite=sum(test&primary_sign),
                        reproduced=sum(test&primary_sign&(y<0)),extended=sum(test&all_sign&(y<0))))
    for mask in ("all","stable","chosen"):
        sub = [t for t in all_pairs if t["beam"]==beam and (mask=="all" or int(t[mask]))]
        print(beam,mask,len(sub),"intrinsic, extended intrinsic, supported, primary and extended in all views",
              sum(t["primary"] for t in sub),sum(t["apertures"] for t in sub),sum(t["usable"]==8 for t in sub),
              sum(t["primary"] and t["reproduced"]==8 for t in sub),
              sum(t["apertures"] and t["extended"]==8 for t in sub))
    arows = [t for t in selected if t["beam"]==beam]
    for label,subset in (("primary", [t for t in arows if (t["n"],t["box"],t["cut"]) in primary]),
                          ("all",arows)):
        for field in ("gas","total","Q"):
            x = np.array([t[field] for t in subset])
            print(beam,label,field,x.min(),np.median(x),x.max())
write("matched",all_pairs)
write("selected",selected)
print("HOST_APERTURES_VERIFIED")
