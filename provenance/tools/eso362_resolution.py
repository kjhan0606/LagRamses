"""Check higher-resolution support at the four fixed ESO 362-G011 radii."""
import json
import sys
from itertools import product
from pathlib import Path

from astropy import units as u
from astropy.coordinates import SkyCoord
import numpy as np

from mhongoose_dr3_photometry import source_at_centres
from mhongoose_dr3_screen import open_registered_images
from rar_wallaby_mom0_geometry import beam_width, geometry, ray_support, read

root, inputs, parent, prior = map(Path,sys.argv[1:])
key = "J0516-37"
target, = (t for t in read(inputs/"targets.csv") if t["id"] == key)
photo, = read(parent/"eso362.csv")
ref, = (r for r in json.loads((prior/"light.json").read_text()) if r["galaxy"] == target["galaxy"])
selection, = (s for s in read(parent/"summary.csv") if s["id"] == key and s["count"] == "4")
radii = np.array(ref["radii"])
np.testing.assert_array_equal(radii, [40,96,152,208])
survey = SkyCoord(target["ra"],target["dec"],unit=(u.hourangle,u.deg))
star = SkyCoord(float(photo["ra"]),float(photo["dec"]),unit="deg")
report = {}
for config, table in (("r05", inputs/"files.csv"), ("r00", prior/"r00.csv")):
    manifest = {m["fits_name"]:m for m in read(table) if m["id"] == key}
    image, labels, pb, hdr, wcs = open_registered_images(root/f"dr3_{config}"/key,manifest,config+"_t00")
    major,minor = (float(hdr[k])*3600 for k in ("BMAJ","BMIN"))
    valid = np.isfinite(image) & (image>0) & np.isfinite(pb) & (pb>0)
    label, offsets = source_at_centres(labels,valid,wcs,(survey,star),major)
    detected = valid & (labels==label)
    connected,q,pa,fraction = geometry(np.where(detected,image,0),wcs,survey)
    if config == "r05":
        hi_q,hi_pa = q,pa
        np.testing.assert_allclose([q,pa], [float(selection["q"]),float(selection["pa_deg"])], atol=1e-9, rtol=0)
        y,x = np.nonzero(connected)
        sky = wcs.pixel_to_world(x,y).transform_to(survey.skyoffset_frame())
        east,north = np.average([sky.lon.arcsec,sky.lat.arcsec],axis=1,weights=image[connected])
        centroid = SkyCoord(east*u.arcsec,north*u.arcsec,frame=survey.skyoffset_frame()).icrs
    cases = []
    widths = []
    for centres,ratio,angle,mask in (((survey,star,centroid),hi_q,hi_pa,connected),
                                     ((survey,star),ref["stellar_q"],float(photo["pa1_25p5"]),detected)):
        for origin,dq,dp in product(centres,(-.05,0.,.05),(-5.,0.,5.)):
            widths.append(beam_width(major,minor,float(hdr["BPA"]),(angle+dp)%180,ratio+dq)[0].max())
            cases.append(ray_support(mask,wcs,origin,ratio+dq,(angle+dp)%180,radii))
    assert len(cases)==45
    support = np.logical_and.reduce(cases)
    support = support & support[:,::-1]
    common = support.all(axis=0)
    if config == "r05":
        original = common
        np.testing.assert_array_equal(np.flatnonzero(original),ref["pairs"])
        np.testing.assert_allclose(max(widths),ref["worst_fwhm_arcsec"],rtol=1e-11)
    joint = original & common
    report[config] = dict(beam_arcsec=[major,minor], label=label, offsets_arcsec=offsets,
                          max_fwhm_arcsec=float(max(widths)), pairs_each_radius=support.sum(axis=1).tolist(),
                          pairs=np.flatnonzero(common).tolist(), shared=np.flatnonzero(joint).tolist(),
                          passes=bool(max(widths)*2 <= 56 and joint[5] and joint.sum()>=7))
print(json.dumps(report,indent=2,allow_nan=False))
