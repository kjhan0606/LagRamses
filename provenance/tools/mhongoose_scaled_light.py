"""Test the four fixed radii under both stellar and H I image geometries."""
import json
from itertools import product
from pathlib import Path
import sys

from astropy import units as u
from astropy.coordinates import SkyCoord
import numpy as np

from eso_pair_sources import stars
from mhongoose_dr3_photometry import source_at_centres
from mhongoose_dr3_screen import open_registered_images
from rar_wallaby_mom0_geometry import beam_width, common_symmetric_rays, ray_support, read

root, inputs, parent = map(Path, sys.argv[1:])
targets = {r["id"]: r for r in read(inputs/"targets.csv")}
files = read(inputs/"files.csv")
old_cases = read(parent/"geometry.csv")
photos = read(inputs/"photometry.csv") + read(parent/"eso362.csv")
results = []
for row in read(parent/"summary.csv"):
    if int(row["count"]) != 4 or not int(row["independent_imaging_candidate"]):
        continue
    key = row["id"]
    target = targets[key]
    photo, = (p for p in photos if p["object"] == row["s4g"])
    survey = SkyCoord(target["ra"], target["dec"], unit=(u.hourangle, u.deg))
    stellar = SkyCoord(float(photo["ra"]), float(photo["dec"]), unit="deg")
    folder = root/("dr3_eso362" if key == "J0516-37" else "dr3_s4g")
    try:
        centre, _, mass, audit = stars(folder, photo, float(target["distance_mpc"]), restore_edges=True)
        stellar_audit = dict(mass_msun=float(mass.sum()), centre_offset_arcsec=float(centre.separation(stellar).arcsec),
                             audit=audit)
    except ValueError as exc:
        stellar_audit = dict(failed=str(exc))
    manifest = {r["fits_name"]: r for r in files if r["id"] == key}
    image, labels, pb, hdr, wcs = open_registered_images(root/"dr3_r05"/key, manifest)
    major, minor = [float(hdr[k])*3600 for k in ("BMAJ","BMIN")]
    valid = np.isfinite(image) & (image > 0) & np.isfinite(pb) & (pb > 0)
    label, offsets = source_at_centres(labels, valid, wcs, (survey,stellar), major)
    assert label == int(row["source"])
    support = valid & (labels == label)
    gap = int(row["spacing_arcsec"])
    radii = 40 + gap*np.arange(4)
    assert radii[-1] == int(row["outer_arcsec"])
    previous = [c for c in old_cases if c["id"] == key and int(c["count"]) == 4]
    assert len(previous) == 27
    mask = common_symmetric_rays(previous)
    assert int(mask.sum()) == int(row["common_pairs"]) and mask[5]
    trials = []
    q = 1-float(photo["ellip1_25p5"])
    pa = float(photo["pa1_25p5"])%180
    for origin, dq, dp in product((survey,stellar), (-.05,0.,.05), (-5.,0.,5.)):
        qt = min(q+dq, 1.)
        assert qt > 0
        width = beam_width(major, minor, float(hdr["BPA"]), (pa+dp)%180, qt)[0]
        ok = ray_support(support,wcs,origin,qt,(pa+dp)%180,radii).all(axis=0)
        trials.append(dict(max_beam=float(width.max()), support_all_rings="".join(str(int(x)) for x in ok)))
    shared = common_symmetric_rays(previous + trials)
    worst = max(max(t["max_beam"] for t in trials), float(row["max_ray_fwhm_arcsec"]))
    results.append(dict(galaxy=target["galaxy"], radii=radii.tolist(), survey_and_optical_offsets=offsets,
                        hi_q=float(row["q"]), stellar_q=q, pa_difference_deg=abs((pa-float(row["pa_deg"])+90)%180-90),
                        spacing_arcsec=gap, worst_fwhm_arcsec=worst, pairs=np.flatnonzero(shared).tolist(),
                        coverage_pass=bool(2*worst <= gap and shared[5] and shared.sum() >= 7),
                        stellar=stellar_audit, stellar_isophote_arcsec=float(photo["sma1_25p5"])))
assert len(results) == 3
print(json.dumps(results, indent=2, allow_nan=False))
