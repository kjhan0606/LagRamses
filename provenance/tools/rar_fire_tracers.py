"""Separate circular speed and neutral tracer changes in the eight host transfers."""
import csv
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from native import frame, unit, SI, write
from projection import maps
from regular import measure


def read(f):
    with open(f+".csv") as stream:
        return list(csv.DictReader(stream))


def contrast(v):
    assert min(v)>0.
    return 2*np.log10(v[1]/v[0])-np.log10(10.25/8.25)


def evaluate(gas, normal, speed, change, host, eligible):
    X0 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    for angle in range(0, 360, 45):
        pa = np.deg2rad(angle)
        X = np.cos(pa)*X0 + np.sin(pa)*np.cross(normal, X0)
        Y = np.cross(normal, X)
        u = gas[:,:3]@X
        R = np.hypot(u,gas[:,:3]@Y)
        px, py = [np.floor(q/dx+size/2).astype(int) for q in (u,gas[:,:3]@(c*Y-s*normal))]
        assert min(px.min(),py.min())>=0 and max(px.max(),py.max())<size
        w = gas[:,3]*gas[:,7]

        def image(value):
            return np.bincount(px*size+py,weights=w*value,minlength=size**2)

        models = {}
        for k, curve in speed.items():
            models[k] = s*u*np.interp(R, np.r_[0.,nodes], np.r_[0.,curve])/np.maximum(R,1.e-12)
        for beam,*args in maps(gas,normal,pa,inc,dx):
            if not beam:
                continue
            info, orig_share, orig_side, use, fit, _ = measure(*args)
            regular = info["regular"]
            k0, k1, k2, kside, allflux = weights[beam]
            applied = {}
            support = []
            for sign in (0,-1,1):
                factor = 1. + sign*change
                flux = image(factor)
                den = k2@flux
                bright = k0@flux
                assert min(den)>0 and min(bright)>0
                frac = bright/(allflux@flux)
                side = (kside@flux)/bright
                ok = (frac>=.01)&(side>=.2)&(side<=.8)
                if sign==0:
                    np.testing.assert_allclose(frac,orig_share[indices],atol=1.e-10,rtol=0)
                    np.testing.assert_allclose(side,orig_side[indices],atol=1.e-10,rtol=0)
                    np.testing.assert_array_equal(use[indices],ok)
                    native = k1@image(gas[:,4:7]@(s*Y+c*normal))/den
                    np.testing.assert_allclose(native,fit[indices],rtol=0,atol=1.e-7)
                support.append(ok.all())
                for model in ("Q","total"):
                    v = k1@image(factor*models[sign,model])/den
                    applied["changed",sign,model] = v
                    applied["fixed",sign,model] = k1@image(models[sign,model])/(k2@image(1.))
                    if sign == 0:
                        old = previous[host,angle,beam]
                        assert int(old["regular"])==regular and int(old["usable"])==int(ok[0])
                        np.testing.assert_allclose(v[0],float(old[model]),rtol=0,atol=1.e-7)
                        np.testing.assert_allclose(native[0]*info["direction"],float(old["gas"]),
                                                   rtol=0,atol=1.e-7)
                        np.testing.assert_allclose(v,applied["fixed",sign,model],rtol=1.e-12)
                    if angle==0:
                        # Check against an explicit forward convolution of the perturbed image.
                        fields = np.stack([flux,image(factor*models[sign,model])]).reshape(2,size,size)
                        blur = gaussian_filter(fields,(0.,width[beam],width[beam]),mode="constant",truncate=4.)
                        brute = (masks*(blur[1]*f)).sum(axis=(1,2))/(masks*(blur[0]*f*f)).sum(axis=(1,2))
                        np.testing.assert_allclose(v,brute,atol=1.e-7,rtol=0.)
            assert all(np.min(v)>0 for v in applied.values())
            for method in ("fixed","changed"):
                row = dict(host=host, beam=beam, angle=angle, method=method, regular=regular,
                           eligible=eligible, both=int(all(support)), original_support=int(support[0]))
                for model in ("Q","total"):
                    series = {}
                    for sign,label in ((0,"base"),(-1,"minus"),(1,"plus")):
                        a = applied[method,sign,model]
                        row[f"{model}_{label}_v1"], row[f"{model}_{label}_v2"] = a
                        series[sign] = contrast(a)
                        row[f"{model}_{label}"] = series[sign]
                    row[model] = series[1]-series[-1]
                row["difference"] = row["Q"]-row["total"]
                views.append(row)


nodes = np.arange(1,161)/8
dx, size, inc = .1,440,np.pi/3
c,s = np.cos(inc),np.sin(inc)
axis = dx*(np.arange(size)-(size-1)/2.)
radius = np.hypot(axis[:,None],axis[None,:]/c)
f = s*axis[:,None]/radius
indices = [15,19]
masks = np.floor(2*radius)[None,:,:] == (1+np.array(indices))[:,None,None]
aperture = (radius>=.5)&(radius<10.5)
weightbank = [masks.astype(float), masks*f, masks*f*f, masks*(f>0)]
width = {beam:beam/(2.354820045*dx) for beam in (1,2)}
weights = {}
for beam, sigma in width.items():
    def smooth(x):
        # Boolean masks must not quantize fractional beam weights.
        return gaussian_filter(x.astype(float),(0.,sigma,sigma),mode="constant",truncate=4.).reshape(len(x),-1)
    weights[beam] = [smooth(t) for t in weightbank]+[smooth(aperture[None,:,:].astype(float))[0]]
previous = {(t["host"],int(t["angle"]),float(t["beam"])):t
            for t in read("rotation") if float(t["r"])==8.25}
assert len(previous)==128
hosts = "m11b m11c m11d m11e m11h m11i m11q m11v".split()
views, intrinsic = [], []
for host in hosts:
    direction = read(host+"_direction")
    profiles = read(host+"_profiles")
    scores = read(host+"_contrast")
    assert len(scores)==9 and len(direction)==10 and len(profiles)==1440
    assert all(row["host"]==host for row in direction+profiles+scores)
    with np.load(host+".npz",allow_pickle=False) as d:
        gas = d["gas"]
    normal = frame(gas,10.)
    x = gas[:,:3]
    R = np.linalg.norm(x-(x@normal)[:,None]*normal,axis=1)
    group = np.searchsorted([float(t["end"]) for t in direction[:-1]], R, side="right")
    change = np.array([float(t["change"]) for t in direction])[group]
    np.testing.assert_allclose(np.bincount(group,weights=gas[:,3]),[float(t["gas"]) for t in direction],
                               rtol=1.e-10,atol=0.)
    speed = {}
    eligible = int(scores[0]["eligible"])
    for n in (512,256,384):
        info = {int(t["sign"]):t for t in scores if int(t["n"])==n}
        record = dict(host=host,n=n,eligible=eligible,cosine=info[0]["cosine"],moved=info[1]["moved"],
                      max_error=max(float(t["max_baryon_shift"]) for t in info.values()))
        for model in ("bar","total","Q"):
            for sign in (0,-1,1):
                lines = [t for t in profiles if int(t["n"])==n and int(t["sign"])==sign]
                np.testing.assert_array_equal([float(t["r"]) for t in lines],nodes)
                g = np.array([float(t[model]) for t in lines])
                d = np.log10(g[81]/g[65])
                np.testing.assert_allclose(d,float(info[sign][model]),rtol=0,atol=1.e-12)
                if n==512 and model!="bar":
                    speed[sign,model] = np.sqrt(g*nodes/SI)
            record[model+"_base"] = float(info[0][model])
            record[model] = float(info[1][model])-float(info[-1][model])
        intrinsic.append(record)
    evaluate(gas,normal,speed,change,host,eligible)
    print(host,flush=True)
assert len(views)==256 and len(intrinsic)==24
write("intrinsic",intrinsic)
write("views",views)
stats = []
for h in hosts:
    for beam in (1,2):
        for method in ("fixed","changed"):
            raw = [t for t in views if (t["host"],t["beam"],t["method"])==(h,beam,method)]
            assert len(raw)==8
            for cut in ("supported","regular"):
                sample = [t for t in raw if t["both"] and (cut=="supported" or t["regular"])]
                row = dict(host=h,beam=beam,method=method,selection=cut,eligible=raw[0]["eligible"],
                           count=len(sample),positive=sum(t["difference"]>0 for t in sample))
                for k in ("Q","total","difference"):
                    vals = [t[k] for t in sample]
                    row[k],row[k+"_lo"],row[k+"_hi"] = np.quantile(vals,[.5,0,1]) if vals else ("","","")
                stats.append(row)
write("summary",stats)
print("TRACER_TRANSFER_VERIFIED")
