"""Screen two outer annuli on registered moment-zero maps without spectral data."""
import csv
import hashlib
import sys
from itertools import product
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy import units as u

sys.path.insert(0, ".")
from mhongoose_dr3_screen import open_registered_images
from rar_wallaby_mom0_geometry import geometry, read, beam_width, ray_support

base = Path("/home/kjhan/BackUP/rar/data")
radii = np.arange(36,325,4)
kpc = 1000*u.arcsec.to(u.rad)
stellar = {t["object"]:SkyCoord(float(t["ra"]),float(t["dec"]),unit="deg")
           for t in read(base/"mhongoose/w1_screen/s4g.csv")}
overview, pairs, masks = [], [], []


def write(name, rows):
    with open(name+".csv","x") as out:
        tab = csv.DictWriter(out,list(rows[0]),lineterminator="\n")
        tab.writeheader()
        tab.writerows(rows)


def scan(survey, name, source, image, hdr, wcs, anchors, reference, independent, distance):
    sky = next(iter(anchors.values()))
    good, q0, pa0, share = geometry(image, wcs, sky)
    major, minor = (float(hdr[t])*3600 for t in ("BMAJ","BMIN"))
    angle = float(hdr["BPA"])
    if survey=="MHONGOOSE":
        y,x = np.nonzero(good)
        offsets = wcs.pixel_to_world(x,y).transform_to(sky.skyoffset_frame())
        east,north = np.average([offsets.lon.arcsec, offsets.lat.arcsec],axis=1,weights=image[good])
        anchors["HI"] = SkyCoord(east*u.arcsec,north*u.arcsec,frame=sky.skyoffset_frame()).icrs
        q, pa = "q","pa_deg"
    else:
        q, pa = "hi_q","hi_pa_deg"
    np.testing.assert_allclose([q0,pa0], [float(reference[0][t]) for t in (q,pa)], atol=1.e-8,rtol=0.)
    worst = 0.
    covered = np.ones((len(radii),11),bool)
    for centre,dq,dp in product(anchors.values(),(-.05,0,.05),(-5,0,5)):
        axis, direction = min(1.,q0+dq), (pa0+dp)%180
        assert axis>0
        worst = max(worst,beam_width(major,minor,angle,direction,axis)[0].max())
        covered &= ray_support(good,wcs,centre,axis,direction,radii)
    common = covered & covered[:,::-1]
    assert len(reference)==7
    for t in reference:
        if survey=="MHONGOOSE":
            rr = int(t["middle"])+np.array([-32,0,32])
            n, major_key = "common_pairs","major_axis"
        else:
            rr = [int(v) for v in t["radii_arcsec"].split()]
            n, major_key = "common_symmetric_pairs","has_major_axis"
        m = common[np.searchsorted(radii,rr)].all(axis=0)
        assert (m.sum(), m[5])==(int(t[n]),bool(int(t[major_key]))), (name,t)
    robust = common.copy()
    robust[1:-1] &= common[:-2]&common[2:]
    for r,m,h in zip(radii,common,robust):
        masks.append(dict(galaxy=name,r=r,common="".join(map(str,m.astype(int))),
                          usable_with_shift="".join(map(str,h.astype(int))) if 40<=r<=320 else ""))
    meta = dict(survey=survey,galaxy=name,id=source,d_mpc=distance or "",q=q0,pa=pa0,
                width=worst,independent_screen=int(independent))
    inner = 117.062 if name=="NGC1672" else 0.
    count = len(pairs)
    for i,a in enumerate(radii):
        if a<=inner or a<40 or not common[i,5]:
            continue
        for j,b in enumerate(radii):
            if b>320 or b-a < 2*worst:
                continue
            mask = common[i]&common[j]
            if not mask[5] or mask.sum()<7:
                continue
            shifted = robust[i]&robust[j]
            stable = int(shifted[5] and shifted.sum()>=7)
            lim = max(7/(kpc*a),2/(kpc*(b-a)))
            physical = "" if distance is None else int(distance*kpc*a>7 and distance*kpc*(b-a)>=2)
            pairs.append(dict(**meta,a=a,b=b,rays=mask.sum(),stable=stable,minimum_mpc=lim,physical=physical))
    group = pairs[count:]
    stable = [t for t in group if t["stable"]]
    usable = [t for t in stable if t["physical"]==1]
    overview.append(dict(**meta,angular=len(group),stable=len(stable),
                         min_mpc=min((t["minimum_mpc"] for t in stable),default=""),
                         physical=len(usable) if distance else ""))
    print(name, len(group), len(stable), len(usable) if distance else "-", flush=True)


prior = read(Path("mh_ref.csv"))
manifest = read(Path("mh_files.csv"))
for t in read(Path("targets.csv")):
    key = t["id"]
    ref = [r for r in prior if r["id"]==key]
    p = ref[0]
    images = {r["fits_name"]:r for r in manifest if r["id"]==key}
    img,mask,pb,hdr,wcs = open_registered_images(base/"mhongoose/dr3_r05"/key,images)
    anchors = dict(survey=SkyCoord(t["ra"],t["dec"],unit=(u.hourangle,u.deg)))
    if p["s4g"]:
        anchors["stars"] = stellar[p["s4g"]]
    eligible = (float(p["prior_separation_arcsec"])>120 and int(p["prior_development"])==0 and
                int(p["counterpart_count"])==1 and int(p["same_optical_source"])==1 and
                float(p["source_match_arcsec"])<=float(p["beam_major_arcsec"]))
    img = np.where((mask==int(p["source"])) & np.isfinite(pb) & (pb>0),img,0.)
    scan("MHONGOOSE",t["galaxy"],key,img,hdr,wcs,anchors,ref,eligible,float(t["distance_mpc"]))

prior = read(Path("wa_ref.csv"))
targets = {t["name"]:t for t in read(Path("screen.csv")) if t["review_moment0"]=="1"}
for m in read(Path("wa_files.csv")):
    key = m["name"]
    t = targets[key]
    path = base/"wallaby/dr2_mom0"/m["file"]
    assert path.name.endswith("_mom0.fits") and path.stat().st_size==int(m["bytes"])
    assert hashlib.sha256(path.read_bytes()).hexdigest()==m["sha256"]
    img,hdr = fits.getdata(path,header=True)
    anchors = dict(hi=SkyCoord(float(t["ra"]),float(t["dec"]),unit="deg"),stars=stellar[m["s4g"]])
    independent = float(t["prior_arcsec"])>120 and int(t["s4g_matches_120"])==1
    scan("WALLABY",m["s4g"],key,img.squeeze(),hdr,WCS(hdr).celestial,anchors,
         [r for r in prior if r["name"]==key],independent,None)
assert len(overview)==len(set(t["id"] for t in overview))==33
write("overview",overview)
write("pairs",pairs)
write("masks",masks)
print("OUTER_IMAGING_VERIFIED")
