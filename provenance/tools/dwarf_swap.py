"""Hold each donor halo fixed and change only the baryon model at the DDO radii."""
import csv
import json
import numpy as np
from scipy.interpolate import PchipInterpolator

K = 3.0856775814913673e13
hosts = ("m11b","m11c","m11d","m11e","m11h","m11i","m11q","m11v")
meshes = (512,256,384)


def rows(name):
    with open(name+".csv") as src:
        return list(csv.DictReader(src))


def vec(seq, name):
    return np.array([float(t[name]) for t in seq])


def write(name, data):
    with open(name+".csv","x") as out:
        w = csv.DictWriter(out,list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def contrast(x):
    if not np.all(x>0):
        return None
    n = len(x)//3
    y = np.log10(x)
    return y[-n:].mean()-y[:n].mean()


def particles(host):
    with np.load(host+".npz",allow_pickle=False) as src:
        g = src["gas"]
        star = src["star"][:,3].sum()
    mask = np.linalg.norm(g[:,:3],axis=1)<10
    weight = g[:,3]*g[:,7]
    normal = weight[mask]@np.cross(g[mask,:3],g[mask,4:7])
    normal /= np.linalg.norm(normal)
    z = g[:,:3]@normal
    dr = g[:,:3]-z[:,None]*normal
    rad = np.linalg.norm(dr,axis=1)
    good = (abs(z)<1.) & (weight>0) & (rad>.0)
    unit = dr[good]/rad[good,None]
    velocity = g[good,4:7]
    vp = (velocity*np.cross(normal,unit)).sum(axis=1)
    vr = (velocity*unit).sum(axis=1)
    rad,weight = rad[good],weight[good]
    def measure(r):
        m = (rad>=r-.25)&(rad<r+.25)
        w = weight[m]
        if not len(w):
            return 0.,0.,0.,0.
        eff = w.sum()**2/(w@w)
        w = w/w.sum()
        v = w@vp[m]
        return eff,v,w@vr[m],np.sqrt(w@(vp[m]-v)**2)
    return star,measure


forces,checks = rows("forces"),rows("checks")
old = {(t["host"],float(t["r"])):t for t in rows("radii")}
oldn = {(t["host"],float(t["r"])):float(t["neff"]) for t in rows("windows")}
by = ("gal","task","inc","gas","light","ml","mesh","host")
profiles = {}
for t in rows("profiles"):
    if t["kind"]=="plane104":
        profiles.setdefault(tuple(t[k] for k in by),[]).append(t)
tables = {}
for tag in ("core","m11c","m11q","m11v"):
    for t in rows(tag):
        key = (t.get("halo",tag), int(t["n"]))
        radius = float(t.get("R",t.get("radius")))
        tables.setdefault(key,[]).append([radius]+[float(t[k]) for k in ("bar","total","Q")])
native,rings,swaps = [],[],[]
verified = 0
for host in hosts:
    mass,measure = particles(host)
    grids = [np.array(sorted(tables[host,n])) for n in meshes]
    assert all(z.shape==(160,4) for z in grids)
    for z in grids:
        np.testing.assert_array_equal(z[:,0],np.arange(1,161)/8)
    for r in np.arange(.75,10.5,.5):
        t = old[host,r]
        np.testing.assert_allclose(grids[0][int(8*r)-1,1:],[float(t[k]) for k in ("bar","total","Q")],rtol=1.e-8,atol=1.e-24)
        np.testing.assert_allclose(measure(r)[0],oldn[host,r],rtol=1.e-9,atol=1.e-8)
        verified += 1
    for gal in (47,133):
        ref = [t for t in forces if t["host"]=="m11b" and int(t["galaxy"])==gal]
        r = vec(ref,"kpc")
        assert len(r)==(7 if gal==47 else 10)
        fields = np.array([[np.interp(r,z[:,0],v) for v in z[:,1:].T] for z in grids])
        cubic = PchipInterpolator(grids[0][:,0],grids[0][:,1:],axis=0)(r).T
        count,v,vr,sigma = np.array([measure(a) for a in r]).T
        positive = (fields>0).all(axis=(0,1))
        err = np.maximum(abs(fields[1]/fields[0]-1),abs(fields[2]/fields[1]-1)).max(axis=0)
        usable = positive & (err<.05) & (count>=100.)
        tag = dict(host=host,gal=gal,physics="MHD+" if host in ("m11c","m11v") else "Core")
        for i,a in enumerate(r):
            rings.append(dict(**tag,r=a,neff=count[i],error=err[i],ok=int(usable[i]),
                              vphi=v[i],vr=vr[i],disp=sigma[i],bar=fields[0,0,i],total=fields[0,1,i],Q=fields[0,2,i]))
        for grid,(bar,total,q) in zip((*meshes,"pchip"),[*fields,cubic]):
            sc = [contrast(z) for z in (bar,total,q,total-bar,q-bar)]
            pro = bool(min(v)>0)
            native.append(dict(**tag,mesh=grid,stellar=mass,eligible=int(usable.all()),passed=int(sum(usable)),
                               neff=min(count),error=max(err),bar=sc[0],total=sc[1],Q=sc[2],dm=sc[3],need=sc[4],
                               gap=sc[2]-sc[1] if None not in sc[1:3] else None,
                               prograde=int(pro),rotation=contrast(v*v/r) if pro else None,
                               rms_radial=np.sqrt(np.mean(vr**2)),max_disp=max(sigma),
                               rms_Q_total=np.sqrt(np.mean((np.sqrt(K*r*q)-np.sqrt(K*r*total))**2)) if min(q.min(),total.min())>0 else None))
        subset = [t for t in forces if t["host"]==host and int(t["galaxy"])==gal]
        if not subset:
            continue
        np.testing.assert_array_equal(vec(subset,"kpc"),r)
        bn,tn,qn = fields[0]
        for t in checks:
            if int(t["gal"])!=gal or t["host"]!=host:
                continue
            hdr = {k:t[k] for k in by}
            p = profiles[tuple(hdr.values())]
            np.testing.assert_allclose(vec(p,"r"),r,rtol=1.e-12)
            b,q = vec(p,"bar"),vec(p,"Q")
            standard = t["mesh"]=="fine" and ((gal==47 and float(t["inc"])==37.4 and float(t["ml"])==1.) or
                                             (gal==133 and float(t["ml"])==.5))
            assert min(b.min(),q.min(),bn.min(),qn.min())>0
            for kind in ("plane104","plane52","plane208","sphere","wide104"):
                if kind=="wide104" and host!="m11b":
                    continue
                h = vec(subset,kind)
                a0,a1 = contrast(bn+h),contrast(b+h)
                q0,q1 = contrast(qn),contrast(q)
                if kind=="plane104":
                    np.testing.assert_allclose([q1,a1],[float(t["Q"]),float(t["fire"])],atol=1.e-11)
                original = q0-a0
                exchanged = q1-a1
                np.testing.assert_allclose(exchanged-original,(q1-q0)-(a1-a0),atol=1.e-13)
                swaps.append(dict(**hdr,reference=int(standard),kind=kind,ok=int(usable.all()),
                                 dm=contrast(h),bar0=contrast(bn),bar1=contrast(b),
                                 need0=contrast(qn-bn),need1=contrast(q-b),Q0=q0,Q1=q1,
                                 L0=a0,L1=a1,gap0=original,gap1=exchanged,change=exchanged-original,
                                 deltaQ=q1-q0,deltaL=a1-a0,mesh_L=contrast(tn)))
assert verified==160 and len(native)==64 and len(rings)==136
assert sum(t["kind"]=="plane104" for t in swaps)==176
assert sum(t["reference"] and t["kind"]=="plane104" for t in swaps)==20
write("native",native)
write("rings",rings)
write("swaps",swaps)
print(json.dumps(dict(rings=verified,native=len(native),swaps=len(swaps),
                      passed=[(t["host"],t["gal"]) for t in native if t["eligible"] and t["mesh"]==512]),
                 indent=2,allow_nan=False))
