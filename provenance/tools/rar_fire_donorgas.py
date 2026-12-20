"""Project omitted-host forecasts into the same six gas rings as the gravity tests."""
import csv
import sys
import numpy as np
from scipy.ndimage import gaussian_filter
sys.path.insert(0, ".")
from native import frame, unit, SI, write
from projection import maps
from regular import measure


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def beta(v):
    assert v.min()>0
    return np.log10(v) @ coeff


radii = np.arange(7.25, 10., .5)
x = np.log10(radii)
x -= x.mean()
coeff = x/(x@x)
nodes = np.arange(1,161)/8
index = np.searchsorted(nodes, radii)
labels = ["gas","total","Q","hybrid","mean_total"]
fields = {}
for k in ("core", "m11q", "m11c", "m11v"):
    for t in read(k):
        key = t.get("halo",k),int(t["n"]),float(t.get("R",t.get("radius")))
        fields[key] = np.array([float(t[j]) for j in ("bar","total","Q")])
ref = {(int(t["n"]),t["host"]): t for t in read("results") if t["pool"]=="all"}
hosts = sorted({h for _,h in ref})
assert len(hosts)==8
previous = {(t["host"],int(t["angle"]),float(t["beam"]),float(t["radius"])):t
            for t in read("rings") if float(t["dx"])==.1}
prev_views = {}
for name in ("oldviews","m11q_views","m11v_views","m11c_views"):
    for t in read(name):
        if float(t.get("pixel",.1)) == .1 and float(t["beam"]) in (1,2):
            prev_views[t.get("halo",name.split("_")[0]),int(t["angle"]),float(t["beam"])] = t
assert len(prev_views)==128
n, dx = 440,.1
inc = np.pi/3
c,s = np.cos(inc),np.sin(inc)
axis = dx*(np.arange(n)-(n-1)/2)
r = np.hypot(axis[:,None],axis[None,:]/c)
f = s*axis[:,None]/r
mask = np.floor(2*radii)[:,None,None] == np.floor(2*r)
adjoint = {b:gaussian_filter(np.stack([mask*f,mask*f*f]), (0.,0.)+(b/(2.354820045*dx),)*2,
                             mode="constant",truncate=4.).reshape(2,6,-1) for b in (1,2)}
ring_ix = np.searchsorted(np.arange(.75,10.5,.5),radii)
curves = {}
for grid in (512,256,384):
    g = {h:np.array([fields[h,grid,r] for r in nodes]).T for h in hosts}
    for h in hosts:
        others = np.array([g[k] for k in hosts if k!=h])
        dm = others[:,1]-others[:,0]
        if dm.min()<=0:
            raise ValueError(("outward halo",h,grid,dm.min()))
        hybrid = g[h][0]+np.exp(np.mean(np.log(dm),axis=0))
        avg = np.exp(np.mean(np.log(others[:,1]),axis=0))
        acc = np.stack([g[h][1],g[h][2],hybrid,avg])
        assert acc.min()>0
        v = np.sqrt(acc*nodes/SI)
        np.testing.assert_allclose(beta(v[:,index]), [float(ref[grid,h][k]) for k in
                                   ("beta","Q","predicted","mean_total")], atol=1.e-11)
        curves[h,grid] = v

rows, rotation = [], []
for h in hosts:
    with np.load(h+".npz",allow_pickle=False) as d:
        gas = d["gas"]
    normal = frame(gas,10.)
    first = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
    w = gas[:,3]*gas[:,7]
    for angle in range(0,360,45):
        pa = np.deg2rad(angle)
        X = np.cos(pa)*first + np.sin(pa)*np.cross(normal,first)
        Y = np.cross(normal,X)
        u = gas[:,:3] @ X
        R = np.hypot(u, gas[:,:3] @ Y)
        i, j = [np.floor(t/dx+n/2).astype(int) for t in (u,gas[:,:3]@(c*Y-s*normal))]
        def image(v):
            return np.bincount(i*n+j, weights=w*v, minlength=n*n)
        flux = image(1.)
        full = image(gas[:,4:7]@(s*Y+c*normal))
        projected = {}
        for beam, *args in maps(gas,normal,pa,inc,dx):
            if not beam:
                continue
            info,_,_,use,fit,_ = measure(*args)
            prev = prev_views[h,angle,beam]
            for key in ("regular","direction","covered","strict","loose"):
                assert info[key]==int(prev[key]), (h,key,prev[key],info[key])
            np.testing.assert_allclose(info["residual"],float(prev["residual"]),rtol=1.e-8,atol=1.e-10)
            k1,k2 = adjoint[beam]
            den = k2@flux
            assert den.min()>0
            np.testing.assert_allclose(k1@full/den,fit[ring_ix],atol=1.e-7,rtol=0)
            projected[int(beam)] = info,use[ring_ix],fit[ring_ix]*info["direction"],den
        for grid in (512,256,384):
            planes = np.stack([image(s*u*np.interp(R,np.r_[0.,nodes],np.r_[0.,v])/np.maximum(R,1.e-12))
                               for v in curves[h,grid]])
            for beam,(info,mask6,vg,den) in projected.items():
                all_v = np.vstack([vg, (planes @ adjoint[beam][0].T)/den])
                if grid == 512 and h in ("m11c","m11v"):
                    for ix in (1,2,5):
                        record = previous[h,angle,beam,radii[ix]]
                        np.testing.assert_allclose(all_v[:3,ix],[float(record[key]) for key in labels[:3]],
                                                   atol=1.e-7,rtol=0)
                valid = mask6.all() and all_v.min()>0
                tags = dict(host=h,n=grid,angle=angle,beam=beam,regular=info["regular"],strict=info["strict"],
                            loose=info["loose"],covered=int(mask6.sum()),positive=int(all_v.min()>0),valid=int(valid))
                if grid==512:
                    for ix,radius in enumerate(radii):
                        rotation.append(dict(**tags,r=radius,usable=int(mask6[ix]),**dict(zip(labels,all_v[:,ix]))))
                slopes = beta(all_v) if valid else np.full(len(labels),np.nan)
                gas_b, total, q, model, mean = slopes
                rows.append(dict(**tags,**dict(zip(labels, slopes)), bias=gas_b-total,
                                 err_h=model-total,err_Q=q-total,err_mean=mean-total,
                                 hybrid_nearer_to_total=int(abs(model-total)<abs(q-total)) if valid else -1,
                                 hybrid_nearer_to_gas=int(abs(model-gas_b)<abs(q-gas_b)) if valid else -1))
    print(h,flush=True)
assert len(rows)==384 and len(rotation)==768
write("angles",rows)
write("rotation",rotation)
report = []
for h in hosts:
    for grid in (512,256,384):
        for beam in (1,2):
            all_views = [t for t in rows if t["host"]==h and t["n"]==grid and t["beam"]==beam]
            assert len(all_views)==8
            for selection in ("all","regular","strict","loose"):
                subset=[t for t in all_views if selection=="all" or t[selection]]
                good=[t for t in subset if t["valid"]]
                def med(key):
                    return np.median([abs(t[key]) for t in good]) if good else np.nan
                def count(key):
                    return sum(t[key] for t in good)
                report.append(dict(host=h,n=grid,beam=beam,selection=selection,passed=len(subset),valid=len(good),
                                   hybrid_total=count("hybrid_nearer_to_total"),hybrid_gas=count("hybrid_nearer_to_gas"),
                                   bias=med("bias"),hybrid=med("err_h"),Q=med("err_Q"),mean=med("err_mean")))
write("rates",report)
print("FIRE_DONOR_GAS_VERIFIED")
