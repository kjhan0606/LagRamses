"""Compare resolved WALLABY outer pairs with stellar light and NED-D distance indicators."""
import csv
import hashlib
import re
from itertools import product
from pathlib import Path
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from masskernel import (read, write, stars, axes, positions, HELIUM_FACTOR, kernels, field,
                        deposit, geometry, ray_support, beam_width)

data = Path("/home/kjhan/BackUP/rar/data")
wa = data/"wallaby"
light = wa/"outer_s4g"
targets = {t["galaxy"]:t for t in read(Path("overview.csv")) if t["survey"]=="WALLABY" and int(t["stable"])}
assert len(targets)==7
dist = []
with next((data/"ned_distance").glob("NED30.5.1-D-17.1.2-20200415.csv")).open(encoding="latin1") as f:
    catalogue = csv.reader(f)
    for _ in range(13):
        header = next(catalogue)
    assert header[4:10]==["Galaxy ID","m-M","err","D (Mpc)","Method","REFCODE"]
    for row in catalogue:
        if len(row)<9 or row[0].strip():
            continue
        galaxy = re.sub(r"\s+","",row[3])
        if galaxy not in targets:
            continue
        method = row[7].strip()
        if method in ("SNII optical","Ring Diameter"):
            d = float(row[6])
            lo = d*10**(-float(row[5])/5)
            dist.append(dict(galaxy=galaxy,method=method,bibcode=row[8],distance=d,err_modulus=row[5],
                             lower=lo,limit=targets[galaxy]["min_mpc"],event=row[9]))
write("distances",dist)
print(dist,flush=True)
assert len(dist)==4 and set(t["galaxy"] for t in dist)=={"NGC5105","NGC4897"}
rr = np.arange(36,85,4)
steps = [(384,192),(768,192),(1152,288),(1536,192)]
kern = [kernels(n,b) for n,b in steps]
out, maps, phot = [], [], []
wafiles = read(Path("wa_files.csv"))
survey = read(Path("screen.csv"))
for p in read(light/"photometry.csv"):
    galaxy = p["object"]
    estimates = [t for t in dist if t["galaxy"]==galaxy]
    D = min(t["distance"] for t in estimates)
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
    print(phot[-1],flush=True)
    frames = [(q0,pa0),(1-float(p["ellip1_25p5"]),float(p["pa1_25p5"])%180)]
    common = np.ones((len(rr),11),bool)
    worst = 0.
    values = []
    for phase,(q,pa) in enumerate(frames):
        for anchor,dq,dp in product((stellar,hi),(-.05,0,.05),(-5.,0.,5.)):
            qt = min(q+dq,1.)
            common &= ray_support(support,wcs,anchor,qt,(pa+dp)%180,rr)
            worst = max(worst,beam_width(major,minor,float(hdr["BPA"]),(pa+dp)%180,qt)[0].max())
        rot = axes(np.rad2deg(np.arccos(q)),pa)
        sx,hx = [positions(z,centre,rot) for z in (sky,gas)]
        for (n,b),mat in zip(steps,kern):
            f = np.array([field(deposit(xy*scale,mass,n,b),mat[:,:,j],n*scale/b,rr)[0]
                          for j,(xy,mass) in enumerate(((sx,sm),(hx,hm)))])
            for r,(s,g) in zip(rr,f.T):
                maps.append(dict(galaxy=galaxy,frame=("HI","stars")[phase],n=n,box=b,r=r,star=s,gas=g))
            values.append(np.array([(1,1),*product((.6,1.4),(.8,1.2))])@f)
    v = np.array(values)
    def mismatch(i,j):
        return np.abs(np.log10(v[:,:,j]/v[:,:,i]))
    for a in read(Path("pairs.csv")):
        if a["galaxy"]!=galaxy or not int(a["stable"]):
            continue
        x,y = int(a["a"]),int(a["b"])
        i,j = np.searchsorted(rr,[x,y])
        test = np.r_[i-1:i+2,j-1:j+2]
        rays = common[test].all(axis=0)
        rays &= rays[::-1].copy()
        assert np.all(v[:,:,test]>0)
        delta = mismatch(i,j)
        lo = min(t["lower"] for t in estimates)
        out.append(dict(galaxy=galaxy,a=x,b=y,D=D,r1=x*scale,r2=y*scale,
                        distance_pass=int(lo>float(a["minimum_mpc"])),
                        coverage=int(y-x>=2*worst and rays[5] and rays.sum()>=7),beam=worst,rays=rays.sum(),
                        nominal=delta[3,0],nominal_worst=delta[:,0].max(),box=delta.max(),
                        shifted=max(mismatch(i+k,j+k).max() for k in (-1,0,1))))
assert len(out)==9
write("stellar",phot)
write("profiles",maps)
write("scans",out)
print("WALL_PAIRS_VERIFIED")
