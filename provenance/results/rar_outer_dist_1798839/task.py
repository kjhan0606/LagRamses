"""Test outer WALLABY force matches under distance rescaling and fixed physical heights."""
from pathlib import Path
from itertools import product
import hashlib
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from masskernel import (read, write, stars, axes, positions, HELIUM_FACTOR, kernels, field,
                        deposit, geometry, ray_support, beam_width)

data = Path("/home/kjhan/BackUP/rar/data")
wa = data/"wallaby"
targets = {t["galaxy"]:t for t in read(Path("overview.csv")) if t["survey"]=="WALLABY" and int(t["stable"])}
prior = read(Path("prior.csv"))
pairs = [t for t in read(Path("pairs.csv")) if t["survey"]=="WALLABY" and int(t["stable"])]
rr = np.arange(36,85,4)
steps = [(384,192),(768,192),(1152,288),(1536,192)]
distances = (28,30,32,34,36,38,40,45,50,60,70,80)
wafiles = read(Path("wa_files.csv"))
survey = read(Path("screen.csv"))
phot, masks, sources = [], [], {}
for light in [wa/"outer_s4g",wa/"outer_s4g_more"]:
    for p in read(light/"photometry.csv"):
        galaxy = p["object"]
        D = 40.
        scale = D*1000*u.arcsec.to(u.rad)
        t = targets[galaxy]
        m, = (a for a in wafiles if a["name"]==t["id"])
        row, = (a for a in survey if a["name"]==m["name"])
        path = wa/"dr2_mom0"/m["file"]
        assert path.name.endswith("_mom0.fits") and hashlib.sha256(path.read_bytes()).hexdigest()==m["sha256"]
        image,hdr = fits.getdata(path,header=True)
        image = image.squeeze()
        assert image.ndim==2 and hdr["BUNIT"].lower().replace(" ","")=="jy/beam*hz"
        wcs = WCS(hdr).celestial
        hi = SkyCoord(float(row["ra"]),float(row["dec"]),unit="deg")
        stellar = SkyCoord(float(p["ra"]),float(p["dec"]),unit="deg")
        support,q0,pa0,share = geometry(image,wcs,hi)
        np.testing.assert_allclose([q0,pa0],[float(t["q"]),float(t["pa"])],atol=1.e-8)
        centre,sky,sm,audit = stars(light,p,D,restore_edges=True)
        major,minor = [float(hdr[k])*3600 for k in ("BMAJ","BMIN")]
        omega = np.pi*major*minor/(4*np.log(2))
        pix = abs(np.linalg.det(wcs.pixel_scale_matrix))*3600**2
        y,x = np.nonzero(support)
        # Nearby approximation at z=0, omitting the WALLABY flux correction.
        hm = HELIUM_FACTOR*2.12*image[y,x].astype(float)*pix/omega*(1000*scale)**2
        gas = wcs.pixel_to_world(x,y)
        phot.append(dict(galaxy=galaxy,D=D,gas=hm.sum(),stars=sm.sum(),fraction=share,
                         star_mask=audit["masked_fraction"],star_frac=audit["p3_corrected_mjy"]/audit["cat_total_mjy"],
                         flux_check=audit["restored_mjy"]/audit["p3_raw_mjy"],q_star=1-float(p["ellip1_25p5"]),
                         pa_star=float(p["pa1_25p5"])%180,q_hi=q0,pa_hi=pa0))
        print("measured", galaxy, flush=True)
        frames = [(q0,pa0),(1-float(p["ellip1_25p5"]),float(p["pa1_25p5"])%180)]
        common = np.ones((len(rr),11),bool)
        worst = 0.
        parts = []
        for phase,(q,pa) in enumerate(frames):
            for anchor,dq,dp in product((stellar,hi),(-.05,0,.05),(-5.,0.,5.)):
                qt = min(q+dq,1.)
                common &= ray_support(support,wcs,anchor,qt,(pa+dp)%180,rr)
                worst = max(worst,beam_width(major,minor,float(hdr["BPA"]),(pa+dp)%180,qt)[0].max())
            rot = axes(np.rad2deg(np.arccos(q)),pa)
            sx,hx = [positions(z,centre,rot) for z in (sky,gas)]
            parts.append(((sx,sm),(hx,hm)))
        sources[galaxy] = parts
        for row in pairs:
            if row["galaxy"]!=galaxy:
                continue
            a,b = int(row["a"]),int(row["b"])
            i,j = np.searchsorted(rr,[a,b])
            rays = common[np.r_[i-1:i+2,j-1:j+2]].all(axis=0)
            rays &= rays[::-1].copy()
            masks.append(dict(galaxy=galaxy,a=a,b=b,min_mpc=float(row["minimum_mpc"]),rays=rays.sum(),
                              beam=worst,coverage=int(b-a>=2*worst and rays[5] and rays.sum()>=7)))
assert len(masks)==len(pairs)==27 and set(sources)==set(targets)
write("photometry",phot)
write("masks",masks)


def match(v):
    # Ratio x = (M/L / 0.5) / gas scale spans [0.5,1.75].
    # The inequalities are linear in x, so their intersection is an interval.
    s,g = v[...,0,:],v[...,1,:]
    lo,hi = .5,1.75
    extremes = np.stack([s*lo+g,s*hi+g])
    assert np.all(extremes>0)
    delta = np.log10(extremes[...,0]/extremes[...,1])
    individual = np.maximum(0,np.maximum(delta.min(axis=0),-delta.max(axis=0)))
    nominal = np.abs(np.log10((s+g)[...,0]/(s+g)[...,1])).max()
    def interval(tol):
        x,y = lo,hi
        factor = 10**tol
        for i,j in [(0,1),(1,0)]:
            A,B = s[...,i]-factor*s[...,j],factor*g[...,j]-g[...,i]
            if np.any((A==0)&(B<0)):
                return 1.,0.
            x = max(x,(B[A<0]/A[A<0]).max(initial=-np.inf))
            y = min(y,(B[A>0]/A[A>0]).min(initial=np.inf))
        return x,y
    lower,upper = 0.,nominal
    for _ in range(24):
        mid = .5*(lower+upper)
        x,y = interval(mid)
        if x<=y:
            upper = mid
        else:
            lower = mid
    x,y = interval(upper+1.e-11)
    assert x<=y
    pred = (.5*(x+y))*s+g
    assert np.abs(np.log10(pred[...,0]/pred[...,1])).max()<=upper+1.e-9
    x,y = interval(.03)
    assert (x<=y)==(upper<=.03) or lower<=.03<=upper
    return dict(any_one=individual.min(),nominal=nominal,best=upper,worst=np.abs(delta).max(),
                passes=int(x<=y),lo=x if x<=y else "",hi=y if x<=y else "")


def measure(galaxy, d, mats, grids):
    fac = d/40.
    angular = d*1000*u.arcsec.to(u.rad)
    values = []
    for phase,parts in enumerate(sources[galaxy]):
        for (n,box),mat in zip(grids,mats,strict=True):
            b = box*fac
            f = np.array([field(deposit(xy*angular,mass*fac**2,n,b),mat[:,:,j],n*angular/b,rr)[0]
                          for j,(xy,mass) in enumerate(parts)])
            values.append(f)
    return np.array(values)


def test(v,row):
    i,j = np.searchsorted(rr,[row["a"],row["b"]])
    window = np.vstack([v[:,:,[i+k,j+k]] for k in (0,-1,1)])
    return match(v[:,:,[i,j]]),match(window)


# First reproduce the direct distance calculations on their original grids.
mats = [kernels(n,b) for n,b in steps]
for name in ("NGC5105","NGC4897"):
    records = [t for t in prior if t["galaxy"]==name]
    d = float(records[0]["D"])
    v = measure(name,d,mats,[(n,b*40/d) for n,b in steps])
    for t in records:
        row, = (r for r in masks if r["galaxy"]==name and r["a"]==int(t["a"]) and r["b"]==int(t["b"]))
        assert row["coverage"]==int(t["coverage"]) and row["rays"]==int(t["rays"])
        p,z = test(v,row)
        np.testing.assert_allclose([p["nominal"],p["worst"],z["worst"]],
                                   [float(t[k]) for k in ("nominal_worst","box","shifted")],atol=1.e-9,rtol=0.)
print("nine prior pairs verified",flush=True)
# Doubling all dimensions leaves the vertical cell weights fixed.
doubled = kernels(384,384,(.60,.40))
for name in sources:
    a = measure(name,40.,mats[:1],steps[:1])
    b = measure(name,80.,[doubled],steps[:1])
    np.testing.assert_allclose(a,b,rtol=1.e-10,atol=1.e-22)
print("homology verified",flush=True)
rows, profiles = [], []
for d in distances:
    mats = [kernels(n,box*d/40) for n,box in steps]
    for name in sources:
        v = measure(name,d,mats,steps)
        for z,field_data in enumerate(v):
            for r,(s,h) in zip(rr,field_data.T):
                profiles.append(dict(galaxy=name,D=d,frame=z//4,n=steps[z%4][0],box=steps[z%4][1]*d/40,r=r,stars=s,gas=h))
        for t in masks:
            if t["galaxy"]!=name:
                continue
            p,q = test(v,t)
            scale = d*1000*u.arcsec.to(u.rad)
            physical = t["a"]*scale>7 and (t["b"]-t["a"])*scale>=2
            assert bool(physical)==(d>t["min_mpc"])
            rows.append(dict(**t,D=d,physical=int(physical),**p,shifted=q["best"],stable=q["passes"]))
    print(d,flush=True)
write("profiles",profiles)
write("scan",rows)
summary = []
for name in sources:
    filtered = [t for t in rows if t["galaxy"]==name and t["physical"]]
    for mode in ("HI","joint"):
        cases = [t for t in filtered if mode=="HI" or t["coverage"]]
        unique = lambda rr: len(set((t["a"],t["b"]) for t in rr))
        best = min(cases,key=lambda r:r["best"],default={})
        spread = [np.ptp([t["best"] for t in cases if (t["a"],t["b"])==(a,b)])
                  for a,b in set((t["a"],t["b"]) for t in cases)]
        summary.append(dict(galaxy=name,coverage=mode,pairs=unique(cases),states=len(cases),
                            possible=unique(t for t in cases if t["passes"]),
                            stable=unique(t for t in cases if t["stable"]),
                            optimistic=min((t["any_one"] for t in cases),default=""),
                            fixed=min((t["nominal"] for t in cases),default=""),
                            **{k:best.get(k,"") for k in ("best","D","a","b")},spread=max(spread,default="")))
write("limits",summary)
print("WALL_DISTANCE_VERIFIED")
